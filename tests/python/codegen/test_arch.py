# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

"""Unit tests for codegen/kernels/arch.py: the layout rule that a device code generator states
for the tensors of a build (DEVICE_LAYOUT_RULE), and what alignment.h says with and without one.

TensorForge need not be installed: a class that states a rule as it does takes its place.
"""

import re

import pytest
from kernels.aderdg.aderdg import cloneOperand
from kernels.arch import cacheline, emit_header, layout_rule, vector_size
from yateto import Tensor
from yateto.arch import (
    DeviceArchDefinition,
    HostArchDefinition,
    LayoutRule,
    deriveArchitecture,
    fixArchitectureGlobal,
)
from yateto.memory import MemoryLayout


class StatesARule:
    """What the rule is asked of: the class of a routine exporter that reads device layouts."""

    DEVICE_LAYOUTS = True

    @staticmethod
    def device_layout_rule(arch):
        return {"columns": 16, "base": 64}


class StatesNone:
    """An exporter from before there were layout rules."""


@pytest.fixture(autouse=True)
def global_alignment():
    """The tensors take their alignment from a global default: put it back."""
    before = MemoryLayout.DEFAULT_ALIGNMENT_ARCH
    yield
    MemoryLayout.DEFAULT_ALIGNMENT_ARCH = before


def architecture(precision="s", vendor="nvidia"):
    name, backend = {"nvidia": ("sm_90", "cuda"), "amd": ("gfx90a", "hip")}[vendor]
    return deriveArchitecture(
        HostArchDefinition("hsw", precision, None, None),
        DeviceArchDefinition(name, vendor, backend, precision, None),
    )


class TestLayoutRule:
    @pytest.mark.parametrize("precision", ["s", "d"])
    def test_one_simulation_takes_the_rule_as_stated(self, precision):
        rule = layout_rule(StatesARule, architecture(precision))
        assert rule == LayoutRule(16, 64)

    @pytest.mark.parametrize(
        "precision,simulations,columns",
        [
            ("s", 2, 8),
            ("s", 3, 4),
            ("s", 4, 16),
            ("s", 8, 16),
            ("d", 2, 16),
            ("d", 3, 8),
            ("d", 8, 16),
        ],
    )
    def test_fused_simulations_are_not_padded(self, precision, simulations, columns):
        arch = architecture(precision)
        rule = layout_rule(StatesARule, arch, simulations)
        assert rule == LayoutRule(columns, 64)

        # the hand-written code steps the simulations by their number
        arch.setLayoutRule(rule)
        fixArchitectureGlobal(arch)
        fused = Tensor("fused", (simulations, 10, 9), alignStride=True)
        assert fused.memoryLayout().stridei(1) == simulations

    def test_a_generator_without_a_rule_is_refused(self):
        with pytest.raises(RuntimeError, match="needs a TensorForge that states"):
            layout_rule(StatesNone, architecture())

    def test_it_lays_out_the_columns_and_the_storage(self):
        # the degrees of freedom at order 6: 56 basis functions, nine quantities
        arch = architecture()
        fixArchitectureGlobal(arch)
        assert Tensor(
            "Q", (56, 9), alignStride=True
        ).memoryLayout().requiredReals() == (64 * 9)

        arch.setLayoutRule(layout_rule(StatesARule, arch))
        fixArchitectureGlobal(arch)
        layout = Tensor("Q", (56, 9), alignStride=True).memoryLayout()
        assert layout.stridei(1) == 56
        # 504 values, up to the next 64 bytes
        assert layout.requiredReals() == 512

    @pytest.mark.parametrize("aligned,reals", [(False, 20), (True, 32)])
    def test_the_copy_of_an_operand_is_laid_out_as_the_operand(self, aligned, reals):
        # the flux matrix of a viscoacoustic cell: its columns of four values fill
        # the 16 bytes as they are, but it is rounded up only where it aligns
        arch = architecture()
        arch.setLayoutRule(layout_rule(StatesARule, arch))
        fixArchitectureGlobal(arch)
        operand = Tensor("AplusT", (4, 5), alignStride=aligned)
        assert operand.memoryLayout().alignedStride()
        assert operand.memoryLayout().requiredReals() == reals

        copy = cloneOperand(operand, "faceAplusT(0)")
        assert copy.memoryLayout() == operand.memoryLayout()


class TestAlignmentHeader:
    def header(self, tmp_path, arch, **overrides):
        emit_header(arch, str(tmp_path), **overrides)
        text = (tmp_path / "alignment.h").read_text(encoding="utf-8")
        numbers = {
            name: int(value)
            for name, value in re.findall(r"std::size_t (\w+) = (\d+);", text)
        }
        return numbers, text

    @pytest.mark.parametrize("vendor,width", [("nvidia", 64), ("amd", 128)])
    def test_the_architecture_decides_without_a_rule(self, tmp_path, vendor, width):
        arch = architecture(vendor=vendor)
        assert (cacheline(arch), vector_size(arch)) == (width, width)
        numbers, _ = self.header(tmp_path, arch)
        assert numbers == {"Alignment": width, "Vectorsize": width}

    @pytest.mark.parametrize("vendor,cachelineBytes", [("nvidia", 64), ("amd", 128)])
    def test_the_rule_decides_what_a_tensor_starts_on(
        self, tmp_path, vendor, cachelineBytes
    ):
        arch = architecture(vendor=vendor)
        arch.setLayoutRule(layout_rule(StatesARule, arch))
        numbers, text = self.header(tmp_path, arch)
        assert numbers == {"Alignment": cachelineBytes, "Vectorsize": 64}
        assert "its columns: to 16 bytes" in text

    def test_overrides_win(self, tmp_path):
        numbers, _ = self.header(
            tmp_path, architecture(), override_alignment=256, override_vectorsize=32
        )
        assert numbers == {"Alignment": 256, "Vectorsize": 32}
