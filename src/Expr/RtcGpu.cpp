// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#include "Expr/RtcGpu.h"

#include "Expr/Backend.h"
#include "Expr/Binding.h"
#include "Expr/Codegen.h"
#include "Expr/Expand.h"
#include "Expr/Lower.h"
#include "Expr/Program.h"
#include "Reader/Datafield/Grid.h"
#include "Reader/Datafield/Interpolation.h"
#include "Reader/Scripting/DataTable.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace seissol::expr {

namespace {

using reader::scripting::DataType;

std::size_t elementSize(DataType type) {
  switch (type) {
  case DataType::F32:
    return sizeof(float);
  case DataType::F64:
    return sizeof(double);
  case DataType::I32:
    return sizeof(std::int32_t);
  case DataType::I64:
    return sizeof(std::int64_t);
  }
  return sizeof(double);
}

const char* elementType(DataType type) {
  switch (type) {
  case DataType::F32:
    return "float";
  case DataType::F64:
    return "double";
  case DataType::I32:
    return "int";
  case DataType::I64:
    return "long long";
  }
  return "double";
}

/// The element at `bytes`, of type `type`, as a double: exact for every type a column has but the
/// i64 beyond 2^53, which no uniform value is.
double readAsDouble(const char* bytes, DataType type) {
  switch (type) {
  case DataType::F32: {
    float value = 0;
    std::memcpy(&value, bytes, sizeof(value));
    return value;
  }
  case DataType::F64: {
    double value = 0;
    std::memcpy(&value, bytes, sizeof(value));
    return value;
  }
  case DataType::I32: {
    std::int32_t value = 0;
    std::memcpy(&value, bytes, sizeof(value));
    return value;
  }
  case DataType::I64: {
    std::int64_t value = 0;
    std::memcpy(&value, bytes, sizeof(value));
    return static_cast<double>(value);
  }
  }
  return 0;
}

// Addressing for the device kernel. Every column is `base + p * stride +
// offset`, read at its own element type and converted once into the compute
// type -- the same conversion Binding::gatherFrom performs on the host, in the
// same direction, so the two paths cannot disagree about an i32 column.
//
// The thread's point index is `p`, computed in the loop header; `l` is the
// lane-relative index the output tile would have used on the CPU. Only `p`
// appears here, because there is no tile.
std::string gpuLoadInput(std::int32_t index) {
  // The accessor of a column per cell takes its divisor and index as well; which one a column
  // has is decided when the accessors are emitted, so the call goes through a macro.
  const std::string i = std::to_string(index);
  return "LOAD_IN" + i + "(a, p)";
}
std::string gpuLoadState(std::int32_t state) {
  return "(*STATE_AT" + std::to_string(state) + "(a, p))";
}
std::string gpuLoadPersistent(std::int32_t slot) {
  return "a->persistent[" + std::to_string(slot) + " * a->numPoints + p]";
}
std::string gpuStoreOutput(std::int32_t index, const std::string& value) {
  // as the load: which fields the store takes is decided when the accessors are emitted
  return "STORE_OUT" + std::to_string(index) + "(a, p, " + value + ")";
}
std::string gpuStoreState(std::int32_t state, const std::string& value) {
  return "*STATE_AT" + std::to_string(state) + "(a, p) = " + value;
}
std::string gpuStorePersistent(std::int32_t slot, const std::string& value) {
  return "a->persistent[" + std::to_string(slot) + " * a->numPoints + p] = " + value;
}
std::string gpuMatrix(std::int32_t matrix) { return "a->matrix" + std::to_string(matrix); }
std::string gpuBlockBase(std::int32_t block) { return "a->block" + std::to_string(block); }
std::string gpuCellStride(std::int32_t block) {
  return "a->cellStride_block" + std::to_string(block);
}
std::string gpuModeStride(std::int32_t block) {
  return "a->modeStride_block" + std::to_string(block);
}
std::string gpuCellIndex(std::int32_t block) {
  return "a->cellIndex_block" + std::to_string(block);
}
std::string gpuGridParam(GridId grid, GridField field, std::int32_t axis) {
  const std::string g = "a->grid" + std::to_string(grid) + "->";
  const std::string at = "[" + std::to_string(axis) + "]";
  switch (field) {
  case GridField::Min:
    return g + "min" + at;
  case GridField::DeltaInv:
    return g + "deltaInv" + at;
  case GridField::Num:
    return g + "num" + at;
  case GridField::Stride:
    return g + "stride" + at;
  case GridField::ComponentStride:
    return g + "componentStride";
  case GridField::Before:
    return g + "before" + at;
  case GridField::After:
    return g + "after" + at;
  }
  return "0";
}
std::string gpuGridLoad(GridId grid, std::int32_t component, const std::string& offset) {
  const std::string g = std::to_string(grid);
  if (component < 0) {
    // a knot, or the reciprocal of a spacing, of an axis of knots (knotsOf())
    return "seissol_expr_knot" + g + "(a->grid" + g + ", " + offset + ", " +
           std::to_string((-1 - component) / 2) + ", " + std::to_string((-1 - component) % 2) + ")";
  }
  return "seissol_expr_load" + g + "(a->grid" + g + ", " + offset + ", " +
         std::to_string(component) + ")";
}
std::string gpuStoreCheck(GridId grid, CheckKind kind, const std::string& value) {
  // a store of the same value from every thread that finds one; whoever keeps the descriptor
  // reports
  return "if (" + value + ") { a->grid" + std::to_string(grid) + "->" +
         (kind == CheckKind::Window ? "stale" : "outside") + " = 1; }";
}
/// The first check of the program that the point does not meet, counted from 1.
std::string gpuFailCheck(std::int32_t check, const std::string& value) {
  const std::string flag = codegen::FailedFlag;
  return "if (" + flag + " == 0 && (" + value + ")) { " + flag + " = " + std::to_string(check + 1) +
         "; }";
}

/// OpenCL C needs an address space on every pointer that reaches global
/// memory; CUDA and HIP infer it. Emitted rather than hardcoded so the rest of
/// the generator stays dialect-agnostic.
const char* globalQualifier(GpuTarget target) {
  return target == GpuTarget::OpenCl ? "__global " : "";
}

/// `inline` on a device function: `__device__ inline` for CUDA/HIP, plain
/// `inline` for OpenCL C, which has no such qualifier and puts everything on
/// the device by construction.
const char* deviceFunction(GpuTarget target) {
  return target == GpuTarget::OpenCl ? "inline" : "__device__ inline";
}

void emitPrologue(std::ostringstream& out, GpuTarget target) {
  out << "// Generated by seissol::expr. The arithmetic is stringified from\n"
      << "// SEISSOL_EXPR_PW_LIST, the same table the interpreter evaluates.\n";
  if (target == GpuTarget::Hip) {
    // HIPRTC brings the runtime itself (and defines __HIPCC_RTC__), and has no include path for
    // its header, which a compile by hipcc needs; the CUDA side gets its built-ins from nvrtc
    // without an include.
    out << "#ifndef __HIPCC_RTC__\n#include <hip/hip_runtime.h>\n#endif\n";
  }
  if (target == GpuTarget::OpenCl) {
    // Not optional and not conditional on the compute type: an f32 program can
    // still carry an f64 column, and the accessor for it names `double`.
    out << "#pragma OPENCL EXTENSION cl_khr_fp64 : enable\n";
  }

  // One name for a 64-bit unsigned, because the dialects spell it differently
  // and the emitted body should not have to care. `unsigned long` would be
  // 32-bit on a Windows host and is not an OpenCL C type at all.
  out << "typedef " << (target == GpuTarget::OpenCl ? "ulong" : "unsigned long long")
      << " SeissolU64;\n\n";
  // and one for the whole numbers a program computes with (ComputeType::I64)
  codegen::emitIntegerType(out, target == GpuTarget::OpenCl);
  if (target == GpuTarget::OpenCl) {
    // the value of a function from -1 to 1 in binary32, of which the library may make a little more
    // (pwText() in Codegen.cpp); a NaN stays one
    out << deviceFunction(target) << " float seissol_expr_unit(float x) {\n"
        << "  return x > 1.0f ? 1.0f : (x < -1.0f ? -1.0f : x);\n"
        << "}\n\n";
  }

  out << "// Lane indexing, factored out so the same source can be compiled and RUN on\n"
      << "// the host by a test that defines these differently. That is how the\n"
      << "// arithmetic is checked against the interpreter without a device.\n"
      << "#ifndef SEISSOL_EXPR_TID\n";
  // The bound of the block lets the compiler give a thread the registers it can have at that size,
  // and is what the launch uses (GpuBlockSize).
  if (target == GpuTarget::OpenCl) {
    // with SEISSOL_EXPR_SUB_GROUP_SIZE, which the driver defines where the kernel does not build at
    // the width the compiler chose (OpenClSubGroupSize), at that width
    out << "#define SEISSOL_EXPR_TID get_global_id(0)\n"
        << "#define SEISSOL_EXPR_NTHREADS get_global_size(0)\n"
        << "#ifdef " << OpenClSubGroupSize << "\n"
        << "#define SEISSOL_EXPR_KERNEL __kernel __attribute__((reqd_work_group_size("
        << GpuBlockSize << ", 1, 1))) __attribute__((intel_reqd_sub_group_size("
        << OpenClSubGroupSize << ")))\n"
        << "#else\n"
        << "#define SEISSOL_EXPR_KERNEL __kernel __attribute__((reqd_work_group_size("
        << GpuBlockSize << ", 1, 1)))\n"
        << "#endif\n";
  } else {
    out << "#define SEISSOL_EXPR_TID (blockIdx.x * blockDim.x + threadIdx.x)\n"
        << "#define SEISSOL_EXPR_NTHREADS (gridDim.x * blockDim.x)\n"
        << "#define SEISSOL_EXPR_KERNEL extern \"C\" __global__ __launch_bounds__(" << GpuBlockSize
        << ")\n";
  }
  out << "#endif\n\n";
}

/// The descriptors of the states in the argument block: one for all where they lie alike
/// (GpuLayout::stateStride), one per state otherwise.
std::size_t stateDescriptors(const GpuLayout& layout) {
  return layout.stateStride != 0 ? 1 : layout.states;
}

/// The name of the pointer at the place of the point in the states, where they lie alike.
constexpr const char* StatePoint = "seissol_state_point";

/// Whether input `i` is passed by value (see GpuLayout::inputUniform).
bool isUniform(const GpuLayout& layout, std::size_t i) {
  return i < layout.inputUniform.size() && layout.inputUniform[i];
}

/// Whether column `i` is laid out per cell (see GpuLayout::inputPerCell and outputPerCell).
bool isPerCell(const std::vector<bool>& perCell, std::size_t i) {
  return i < perCell.size() && perCell[i];
}

/// The bytes `d` from base + offset to point `p` of a column, as StridedView::displacement: the
/// element of the cell of the point, and the point within it.
void emitDisplacement(std::ostringstream& out, bool perCell) {
  if (perCell) {
    out << "  const SeissolU64 c = p / divisor;\n"
        << "  const SeissolU64 e = index != 0 ? (SeissolU64)index[c] : c;\n"
        << "  const SeissolU64 d = e * stride + (p - c * divisor) * pointStride;\n";
  } else {
    out << "  const SeissolU64 d = p * stride;\n";
  }
}

// --- grid sampling -------------------------------------------------------------
//
// A lookup arrives written out (expandLookups()): the kernel reads the geometry and the elements of
// a grid through its descriptor (codegen::GridDescriptor), whose address stays the same, so that a
// kernel recorded in a graph samples the window that is resident when it runs; and computes the
// sample with the instructions of any other value. Its arithmetic is computed as written
// (Instruction::strict): with __dmul_rn and __dadd_rn on CUDA, which no compiler contracts into a
// fused multiply-add; on HIP in functions without contraction, since its __dmul_rn is a plain
// product unless OCML_BASIC_ROUNDED_OPERATIONS is defined, which clang contracts with a sum once
// it is inlined; and without contraction at all in OpenCL C, where FP_CONTRACT is off in a program
// that samples a grid. The driver keeps the compilers from contracting anywhere; that the samples
// are the same bits as on the host does not depend on it.

/// The descriptor of a grid and the loads of the grids `lowered` samples. Nothing for a program
/// without grids, whose source stays as it was.
void emitGridSampling(std::ostringstream& out,
                      const LoweredProgram& lowered,
                      const GpuLayout& layout,
                      GpuTarget target) {
  if (layout.grids.empty()) {
    return;
  }
  for (std::size_t grid = 0; grid < lowered.gridUses().size(); ++grid) {
    if (lowered.gridUses()[grid].dimensions > 0 && grid >= layout.grids.size()) {
      throw std::invalid_argument("expr: a lookup of grid " + std::to_string(grid) +
                                  ", of which the layout of the kernel knows no array");
    }
  }
  codegen::emitGridDescriptor(out,
                              layout.grids,
                              lowered.gridUses(),
                              "SeissolU64",
                              deviceFunction(target),
                              globalQualifier(target));
  if (!lowered.hasStrict()) {
    return;
  }
  if (target == GpuTarget::OpenCl) {
    out << "#pragma OPENCL FP_CONTRACT OFF\n";
    codegen::emitStrictMacros(out, "((x) + (y))", "((x) - (y))", "((x) * (y))");
  } else if (target == GpuTarget::Hip) {
    const std::array<std::pair<const char*, const char*>, 3> operations = {
        {{"dadd", "+"}, {"dsub", "-"}, {"dmul", "*"}}};
    for (const auto& [function, operation] : operations) {
      out << "__device__ inline double seissol_expr_" << function << "(double x, double y) {\n"
          << "#pragma clang fp contract(off)\n"
          << "  return x " << operation << " y;\n"
          << "}\n";
    }
    out << "\n";
    codegen::emitStrictMacros(
        out, "seissol_expr_dadd(x, y)", "seissol_expr_dsub(x, y)", "seissol_expr_dmul(x, y)");
  } else {
    codegen::emitStrictMacros(out, "__dadd_rn(x, y)", "__dsub_rn(x, y)", "__dmul_rn(x, y)");
  }
}

/// The functions of the percentiles of `lowered`, whose position and interpolation are the same
/// bits as on the host: with __dadd_rn and its kind on CUDA, which no compiler contracts (through
/// the macros of the strict arithmetic, which a test may define for the host); in functions without
/// contraction on HIP and in OpenCL C.
void emitPercentiles(std::ostringstream& out, const LoweredProgram& lowered, GpuTarget target) {
  if (!lowered.usesPercentile()) {
    return;
  }
  codegen::PercentileArithmetic arithmetic;
  arithmetic.qualifier = deviceFunction(target);
  switch (target) {
  case GpuTarget::Cuda:
    codegen::emitStrictMacros(out, "__dadd_rn(x, y)", "__dsub_rn(x, y)", "__dmul_rn(x, y)");
    out << "#ifndef SEISSOL_EXPR_DDIV\n"
        << "#define SEISSOL_EXPR_DDIV(x, y) __ddiv_rn(x, y)\n"
        << "#endif\n\n";
    arithmetic.add = "SEISSOL_EXPR_DADD(x, y)";
    arithmetic.sub = "SEISSOL_EXPR_DSUB(x, y)";
    arithmetic.mul = "SEISSOL_EXPR_DMUL(x, y)";
    arithmetic.div = "SEISSOL_EXPR_DDIV(x, y)";
    break;
  case GpuTarget::Hip:
    arithmetic.prologue = "#pragma clang fp contract(off)";
    break;
  case GpuTarget::OpenCl:
    arithmetic.prologue = "#pragma OPENCL FP_CONTRACT OFF";
    break;
  }
  codegen::emitPercentileFunctions(out, lowered, arithmetic);
}

/// One typed accessor per column, so the element type is resolved at
/// generation time and no per-point switch survives into the kernel.
///
/// The store is a FUNCTION rather than a reference-returning proxy: OpenCL C
/// has no operator overloading, and a second store form for one dialect is
/// exactly the kind of split this generator exists to avoid.
void emitAccessors(std::ostringstream& out,
                   const GpuLayout& layout,
                   const std::string& computeType,
                   GpuTarget target) {
  const std::string global = globalQualifier(target);
  const std::string fn = deviceFunction(target);

  for (std::size_t i = 0; i < layout.inputs.size(); ++i) {
    if (isUniform(layout, i)) {
      // the value itself, already in the compute type; with the arguments in device memory, it
      // changes from call to call and comes by value (SeissolExprDynamic `d` of the point function)
      out << "#define LOAD_IN" << i << "(a, p) (" << (layout.indirect ? "(d)" : "(a)")
          << "->value_in" << i << ")\n";
      continue;
    }
    const char* element = elementType(layout.inputs[i]);
    const bool perCell = isPerCell(layout.inputPerCell, i);
    out << fn << " " << computeType << " load_in" << i << "(" << global
        << "const void* base, SeissolU64 stride, SeissolU64 offset, ";
    if (perCell) {
      out << "SeissolU64 divisor, " << global
          << "const unsigned int* index, SeissolU64 pointStride, ";
    }
    out << "SeissolU64 p) {\n";
    emitDisplacement(out, perCell);
    // A typed load, not a byte copy. gpuRejection() has already established
    // that stride and offset are element multiples, so the address is
    // aligned -- and __builtin_memcpy is not something every device
    // frontend is guaranteed to lower well.
    out << "  " << global << "const char* bytes = (" << global << "const char*)base + offset + d;\n"
        << "  return (" << computeType << ")(*(" << global << "const " << element << "*)bytes);\n"
        << "}\n";
    const std::string n = std::to_string(i);
    out << "#define LOAD_IN" << n << "(a, p) load_in" << n << "((a)->in" << n << ", (a)->stride_in"
        << n << ", (a)->offset_in" << n;
    if (perCell) {
      out << ", (a)->divisor_in" << n << ", (a)->index_in" << n << ", (a)->pointStride_in" << n;
    }
    out << ", p)\n";
  }
  for (std::size_t i = 0; i < layout.outputs.size(); ++i) {
    const char* element = elementType(layout.outputs[i]);
    const bool perCell = isPerCell(layout.outputPerCell, i);
    out << fn << " void store_out" << i << "(" << global
        << "void* base, SeissolU64 stride, SeissolU64 offset, ";
    if (perCell) {
      out << "SeissolU64 divisor, " << global
          << "const unsigned int* index, SeissolU64 pointStride, ";
    }
    out << "SeissolU64 p,\n"
        << "    " << computeType << " v) {\n";
    emitDisplacement(out, perCell);
    out << "  " << global << "char* bytes = (" << global << "char*)base + offset + d;\n"
        << "  *(" << global << element << "*)bytes = (" << element << ")v;\n"
        << "}\n";
    const std::string n = std::to_string(i);
    out << "#define STORE_OUT" << n << "(a, p, v) store_out" << n << "((a)->out" << n
        << ", (a)->stride_out" << n << ", (a)->offset_out" << n;
    if (perCell) {
      out << ", (a)->divisor_out" << n << ", (a)->index_out" << n << ", (a)->pointStride_out" << n;
    }
    out << ", p, v)\n";
  }
  if (layout.states > 0) {
    // A state lies per cell, like a block, and is read and written in place.
    out << fn << " " << global << computeType << "* state_at(" << global
        << "void* base, SeissolU64 pointsPerCell,\n"
        << "    SeissolU64 cellStride, SeissolU64 pointStride, " << global
        << "const unsigned int* cellIndex, SeissolU64 p) {\n"
        << "  const SeissolU64 c = p / pointsPerCell;\n"
        << "  const SeissolU64 m = cellIndex != 0 ? (SeissolU64)cellIndex[c] : c;\n"
        << "  return (" << global << computeType << "*)((" << global
        << "char*)base + m * cellStride + (p - c * pointsPerCell) * pointStride);\n"
        << "}\n";
    for (std::size_t i = 0; i < layout.states; ++i) {
      const std::string n = std::to_string(i);
      if (layout.stateStride != 0) {
        // at a constant offset from the place of the point, which the point function finds once
        out << "#define STATE_AT" << n << "(a, p) ((" << global << computeType << "*)("
            << StatePoint << " + " << i * layout.stateStride << "ull))\n";
        continue;
      }
      out << "#define STATE_AT" << n << "(a, p) state_at((a)->state" << n << ", (a)->ppc_state" << n
          << ", (a)->cellStride_state" << n << ", (a)->pointStride_state" << n
          << ", (a)->cellIndex_state" << n << ", p)\n";
    }
  }
  out << "\n";
}

/// The record of a point that does not meet a check of the program (GpuLayout::failure), as
/// gpuFailureOf() reads it, and how the first such point of all threads claims it. Nothing for a
/// program without checks, whose source stays as it was.
void emitFailureRecord(std::ostringstream& out, const GpuLayout& layout, GpuTarget target) {
  if (!layout.failure) {
    return;
  }
  out << "typedef struct {\n"
      << "  unsigned int failed;\n"
      << "  unsigned int pad;\n"
      << "  SeissolU64 point;\n"
      << "  double inputs[" << std::max<std::size_t>(1, layout.inputs.size()) << "];\n"
      << "} SeissolExprFailure;\n"
      << "#ifndef SEISSOL_EXPR_CLAIM\n"
      << "#define SEISSOL_EXPR_CLAIM(address, value) ("
      << (target == GpuTarget::OpenCl ? "atomic_cmpxchg" : "atomicCAS")
      << "(address, 0u, value) == 0u)\n"
      << "#endif\n\n";
}

/// Where the point does not meet a check, and is the first of all threads: what the record holds of
/// it. After the values of the point are written, so nothing of it stays in a register until here.
void emitFailure(std::ostringstream& out, const GpuLayout& layout) {
  out << "  if (" << codegen::FailedFlag << " != 0 && SEISSOL_EXPR_CLAIM(&a->failure->failed, "
      << "(unsigned int)" << codegen::FailedFlag << ")) {\n"
      << "    a->failure->point = p;\n";
  for (std::size_t i = 0; i < layout.inputs.size(); ++i) {
    out << "    a->failure->inputs[" << i << "] = (double)"
        << gpuLoadInput(static_cast<std::int32_t>(i)) << ";\n";
  }
  out << "  }\n";
}

/// The argument block: one by-value struct for CUDA and HIP, a flat parameter
/// list for OpenCL.
///
/// The struct is what makes the launch arity-independent, and getting the
/// scalar form wrong does not crash -- the parameters land a slot over, `count`
/// is read out of a pointer, and the kernel writes nothing at all. That is why
/// CUDA and HIP use it.
///
/// OpenCL C cannot: a struct passed as a KERNEL argument may not portably
/// contain pointers. So there the parameters are spelled out and immediately
/// gathered into a local struct, which the point function then takes by
/// pointer exactly as on the other targets. The fusion seam stays identical
/// across all three; only the outermost signature differs.
///
/// GpuArguments packs the fields once and offers both views, so the two orders
/// cannot drift.
void emitArgumentStruct(std::ostringstream& out,
                        const GpuLayout& layout,
                        const std::string& computeType,
                        GpuTarget target) {
  const std::string global = globalQualifier(target);
  out << "typedef struct {\n";
  for (std::size_t i = 0; i < layout.inputs.size(); ++i) {
    if (isUniform(layout, i)) {
      // eight bytes like every other field, so the image is a flat append (GpuArguments)
      out << "  " << computeType << " value_in" << i << ";\n";
      if (computeType == "float") {
        out << "  unsigned int pad_in" << i << ";\n";
      }
      continue;
    }
    out << "  " << global << "const void* in" << i << ";\n"
        << "  SeissolU64 stride_in" << i << ";\n"
        << "  SeissolU64 offset_in" << i << ";\n";
    if (isPerCell(layout.inputPerCell, i)) {
      out << "  SeissolU64 divisor_in" << i << ";\n"
          << "  " << global << "const unsigned int* index_in" << i << ";\n"
          << "  SeissolU64 pointStride_in" << i << ";\n";
    }
  }
  for (std::size_t i = 0; i < layout.outputs.size(); ++i) {
    out << "  " << global << "void* out" << i << ";\n"
        << "  SeissolU64 stride_out" << i << ";\n"
        << "  SeissolU64 offset_out" << i << ";\n";
    if (isPerCell(layout.outputPerCell, i)) {
      out << "  SeissolU64 divisor_out" << i << ";\n"
          << "  " << global << "const unsigned int* index_out" << i << ";\n"
          << "  SeissolU64 pointStride_out" << i << ";\n";
    }
  }
  // The matrices are pointers only: their form is baked in. A block is its base, its two strides
  // and its cell index.
  for (std::size_t i = 0; i < layout.matrices.size(); ++i) {
    out << "  " << global << "const void* matrix" << i << ";\n";
  }
  for (std::size_t i = 0; i < layout.blocks.size(); ++i) {
    out << "  " << global << "const void* block" << i << ";\n"
        << "  SeissolU64 cellStride_block" << i << ";\n"
        << "  SeissolU64 modeStride_block" << i << ";\n"
        << "  " << global << "const unsigned int* cellIndex_block" << i << ";\n";
  }
  for (std::size_t i = 0; i < stateDescriptors(layout); ++i) {
    out << "  " << global << "void* state" << i << ";\n"
        << "  SeissolU64 ppc_state" << i << ";\n"
        << "  SeissolU64 cellStride_state" << i << ";\n"
        << "  SeissolU64 pointStride_state" << i << ";\n"
        << "  " << global << "const unsigned int* cellIndex_state" << i << ";\n";
  }
  for (std::size_t i = 0; i < layout.grids.size(); ++i) {
    out << "  " << global << "SeissolExprGrid* grid" << i << ";\n";
  }
  if (layout.failure) {
    out << "  " << global << "SeissolExprFailure* failure;\n";
  }
  out << "  " << global << computeType << "* persistent;\n"
      << "  SeissolU64 numPoints;\n"
      << "  SeissolU64 first;\n"
      << "  SeissolU64 count;\n"
      << "} SeissolExprArgs;\n\n";
}

/// With the arguments in device memory (GpuLayout::indirect), the fields that change from call to
/// call, by value: the values of the uniform inputs, first and count, as
/// GpuArguments::dynamicImage() packs them. No pointers, so a kernel parameter on every target.
void emitDynamicStruct(std::ostringstream& out,
                       const GpuLayout& layout,
                       const std::string& computeType) {
  out << "typedef struct {\n";
  for (std::size_t i = 0; i < layout.inputs.size(); ++i) {
    if (isUniform(layout, i)) {
      out << "  " << computeType << " value_in" << i << ";\n";
      if (computeType == "float") {
        out << "  unsigned int pad_in" << i << ";\n";
      }
    }
  }
  out << "  SeissolU64 first;\n"
      << "  SeissolU64 count;\n"
      << "} SeissolExprDynamic;\n\n";
}

/// The flat parameter list, in the same order as the struct's fields.
void emitFlatParameters(std::ostringstream& out,
                        const GpuLayout& layout,
                        const std::string& computeType) {
  for (std::size_t i = 0; i < layout.inputs.size(); ++i) {
    if (isUniform(layout, i)) {
      out << "    " << computeType << " value_in" << i << ",\n";
      continue;
    }
    out << "    __global const void* in" << i << ", SeissolU64 stride_in" << i
        << ", SeissolU64 offset_in" << i << ",\n";
    if (isPerCell(layout.inputPerCell, i)) {
      out << "    SeissolU64 divisor_in" << i << ", __global const unsigned int* index_in" << i
          << ", SeissolU64 pointStride_in" << i << ",\n";
    }
  }
  for (std::size_t i = 0; i < layout.outputs.size(); ++i) {
    out << "    __global void* out" << i << ", SeissolU64 stride_out" << i
        << ", SeissolU64 offset_out" << i << ",\n";
    if (isPerCell(layout.outputPerCell, i)) {
      out << "    SeissolU64 divisor_out" << i << ", __global const unsigned int* index_out" << i
          << ", SeissolU64 pointStride_out" << i << ",\n";
    }
  }
  for (std::size_t i = 0; i < layout.matrices.size(); ++i) {
    out << "    __global const void* matrix" << i << ",\n";
  }
  for (std::size_t i = 0; i < layout.blocks.size(); ++i) {
    out << "    __global const void* block" << i << ", SeissolU64 cellStride_block" << i
        << ", SeissolU64 modeStride_block" << i << ", __global const unsigned int* cellIndex_block"
        << i << ",\n";
  }
  for (std::size_t i = 0; i < stateDescriptors(layout); ++i) {
    out << "    __global void* state" << i << ", SeissolU64 ppc_state" << i
        << ", SeissolU64 cellStride_state" << i << ", SeissolU64 pointStride_state" << i
        << ", __global const unsigned int* cellIndex_state" << i << ",\n";
  }
  for (std::size_t i = 0; i < layout.grids.size(); ++i) {
    out << "    __global SeissolExprGrid* grid" << i << ",\n";
  }
  if (layout.failure) {
    out << "    __global SeissolExprFailure* failure,\n";
  }
  out << "    __global " << computeType << "* persistent, SeissolU64 numPoints,\n"
      << "    SeissolU64 first, SeissolU64 count";
}

/// Gather the flat parameters into a local struct, so the point function's
/// signature is the same on every target.
void emitFlatGather(std::ostringstream& out, const GpuLayout& layout) {
  out << "  SeissolExprArgs a;\n";
  for (std::size_t i = 0; i < layout.inputs.size(); ++i) {
    if (isUniform(layout, i)) {
      out << "  a.value_in" << i << " = value_in" << i << ";\n";
      continue;
    }
    out << "  a.in" << i << " = in" << i << "; a.stride_in" << i << " = stride_in" << i
        << "; a.offset_in" << i << " = offset_in" << i << ";\n";
    if (isPerCell(layout.inputPerCell, i)) {
      out << "  a.divisor_in" << i << " = divisor_in" << i << "; a.index_in" << i << " = index_in"
          << i << "; a.pointStride_in" << i << " = pointStride_in" << i << ";\n";
    }
  }
  for (std::size_t i = 0; i < layout.outputs.size(); ++i) {
    out << "  a.out" << i << " = out" << i << "; a.stride_out" << i << " = stride_out" << i
        << "; a.offset_out" << i << " = offset_out" << i << ";\n";
    if (isPerCell(layout.outputPerCell, i)) {
      out << "  a.divisor_out" << i << " = divisor_out" << i << "; a.index_out" << i
          << " = index_out" << i << "; a.pointStride_out" << i << " = pointStride_out" << i
          << ";\n";
    }
  }
  for (std::size_t i = 0; i < layout.matrices.size(); ++i) {
    out << "  a.matrix" << i << " = matrix" << i << ";\n";
  }
  for (std::size_t i = 0; i < layout.blocks.size(); ++i) {
    out << "  a.block" << i << " = block" << i << "; a.cellStride_block" << i
        << " = cellStride_block" << i << "; a.modeStride_block" << i << " = modeStride_block" << i
        << "; a.cellIndex_block" << i << " = cellIndex_block" << i << ";\n";
  }
  for (std::size_t i = 0; i < stateDescriptors(layout); ++i) {
    out << "  a.state" << i << " = state" << i << "; a.ppc_state" << i << " = ppc_state" << i
        << "; a.cellStride_state" << i << " = cellStride_state" << i << "; a.pointStride_state" << i
        << " = pointStride_state" << i << "; a.cellIndex_state" << i << " = cellIndex_state" << i
        << ";\n";
  }
  for (std::size_t i = 0; i < layout.grids.size(); ++i) {
    out << "  a.grid" << i << " = grid" << i << ";\n";
  }
  if (layout.failure) {
    out << "  a.failure = failure;\n";
  }
  out << "  a.persistent = persistent; a.numPoints = numPoints;\n"
      << "  a.first = first; a.count = count;\n";
}

void emitStage(std::ostringstream& out,
               const char* name,
               const StageCode& stage,
               const std::vector<std::int32_t>& operands,
               const GpuLayout& layout,
               const std::string& computeType,
               GpuTarget target,
               const codegen::ContractAddressing& contract) {
  // Emitted in two pieces, and that split is the interesting part.
  //
  // The POINT function is the expression and nothing else: no loop, no launch
  // geometry, no assumption about who calls it. A kernel that already owns a
  // loop over the same points can call it from inside, with the interior state
  // still in registers. That is how a projection fuses without this generator
  // learning what a GEMM is.
  //
  // The WRAPPER is the standalone form, and it is what the driver layer loads.
  // With the arguments in device memory, the point function reads them where they lie -- in
  // OpenCL's global address space -- and the values that change from call to call from `d`.
  out << deviceFunction(target) << " void " << name << "_point(\n    ";
  if (layout.indirect) {
    out << globalQualifier(target) << "const SeissolExprArgs* a, const SeissolExprDynamic* d, ";
  } else {
    out << (target == GpuTarget::OpenCl ? "" : "const ") << "SeissolExprArgs* a, ";
  }
  out << "SeissolU64 p) {\n";

  codegen::StageAddressing addressing;
  addressing.loadInput = gpuLoadInput;
  addressing.stateSlots = static_cast<std::int32_t>(layout.states);
  addressing.loadState = gpuLoadState;
  addressing.loadPersistent = gpuLoadPersistent;
  addressing.storeOutput = gpuStoreOutput;
  addressing.storeState = gpuStoreState;
  addressing.storePersistent = gpuStorePersistent;
  addressing.contract = &contract;
  addressing.gridParam = gpuGridParam;
  addressing.gridLoad = gpuGridLoad;
  addressing.storeCheck = gpuStoreCheck;
  addressing.failCheck = gpuFailCheck;

  // where the states lie alike, the place of the point in them, once for all of them
  const bool readsStates = std::ranges::any_of(stage.code,
                                               [&](const Instruction& inst) {
                                                 return inst.op == Opcode::LoadPersistent &&
                                                        inst.imm < addressing.stateSlots;
                                               }) ||
                           std::ranges::any_of(stage.persistent, [&](const Store& store) {
                             return store.target < addressing.stateSlots;
                           });
  if (layout.stateStride != 0 && readsStates) {
    const std::string global = globalQualifier(target);
    out << "  " << global << "char* const " << StatePoint << " = (" << global
        << "char*)state_at(a->state0, a->ppc_state0, a->cellStride_state0, a->pointStride_state0, "
           "a->cellIndex_state0, p);\n";
  }

  // the check of the program that the point does not meet, if any
  const bool fails = codegen::failsPoints(stage);
  if (fails) {
    out << "  int " << codegen::FailedFlag << " = 0;\n";
  }

  // OpenCL C overloads its built-ins; CUDA and HIP get the names of the compute type
  const auto style =
      target == GpuTarget::OpenCl ? codegen::MathStyle::Unqualified : codegen::MathStyle::CNames;
  codegen::emitStageBody(out,
                         stage,
                         operands,
                         computeType == "float" ? ComputeType::F32 : ComputeType::F64,
                         style,
                         addressing,
                         "  ");
  if (fails) {
    emitFailure(out, layout);
  }
  out << "}\n\n";

  out << "SEISSOL_EXPR_KERNEL void " << name << "(";
  if (layout.indirect) {
    // two parameters on every target: the image in device memory, and the dynamic fields
    out << globalQualifier(target) << "const SeissolExprArgs* a, SeissolExprDynamic d) {\n";
    out << "  for (SeissolU64 l = SEISSOL_EXPR_TID; l < d.count; l += SEISSOL_EXPR_NTHREADS) {\n"
        << "    " << name << "_point(a, &d, d.first + l);\n"
        << "  }\n}\n\n";
    return;
  }
  if (target == GpuTarget::OpenCl) {
    out << "\n";
    emitFlatParameters(out, layout, computeType);
    out << ") {\n";
    emitFlatGather(out, layout);
  } else {
    out << "SeissolExprArgs a) {\n";
  }
  // Grid-stride loop, so the launch geometry is free to be whatever the driver
  // layer picks and a short range still uses every thread it was given.
  out << "  for (SeissolU64 l = SEISSOL_EXPR_TID; l < a.count; l += SEISSOL_EXPR_NTHREADS) {\n"
      << "    " << name << "_point(&a, a.first + l);\n"
      << "  }\n}\n\n";
}

std::uint64_t mix(std::uint64_t hash, std::uint64_t value) {
  // FNV-1a style, which is what the rest of the fingerprints here use.
  hash ^= value;
  hash *= 0x100000001b3ULL;
  return hash;
}

} // namespace

bool usesArgumentStruct(GpuTarget target) { return target != GpuTarget::OpenCl; }

const char* describe(GpuRejection rejection) {
  switch (rejection) {
  case GpuRejection::None:
    return "";
  case GpuRejection::Lookup:
    return "it samples a data grid that keeps no array in memory to copy to the device, or looks "
           "one up with coordinates or components it does not have";
  case GpuRejection::ComputedColumn:
    return "a column is bound as a computed value, so the kernel has no address to read";
  case GpuRejection::Permuted:
    return "the point set had to be reordered to group it, and the permutation is host-side";
  case GpuRejection::StatefulProgram:
    return "it declares state with a non-zero initial value, which needs a fill kernel";
  case GpuRejection::HostPointer:
    return "at least one bound pointer is not reachable from the device";
  case GpuRejection::Misaligned:
    return "a column's stride or offset is not a whole number of its elements";
  }
  return "";
}

GpuRejection gpuRejection(const Program& program,
                          const LoweredProgram& lowered,
                          const Binding& binding,
                          const std::function<bool(const void*)>& deviceAccessible) {
  // A lookup is no reason: the kernel samples the grid itself, which makeRtcGpuKernel checks
  // against the grid in the store.
  static_cast<void>(lowered);
  if (!binding.addressable()) {
    return GpuRejection::ComputedColumn;
  }
  if (!binding.permutation().empty()) {
    return GpuRejection::Permuted;
  }
  // Hoisted slots are fine: the buffer is zeroed and precompute writes them.
  // A state the kernel keeps itself is only fine when zero-initialised, for want of a fill; one
  // the table keeps is the table's to initialise.
  for (std::size_t i = 0; i < program.state().size(); ++i) {
    if (!binding.stateKept(i) && program.state()[i].initial != 0.0) {
      return GpuRejection::StatefulProgram;
    }
  }
  for (const auto* set : {&binding.inputs(), &binding.outputs()}) {
    for (const auto& column : *set) {
      const std::size_t element = elementSize(column.tableType);
      const auto& view = column.view.value();
      if (view.byteStride % element != 0 || view.byteOffset % element != 0 ||
          view.pointStride % element != 0) {
        return GpuRejection::Misaligned;
      }
    }
  }
  for (const auto& block : binding.blocks()) {
    const std::size_t element = elementSize(block.type);
    if (block.cellStride % element != 0 || block.modeStride % element != 0) {
      return GpuRejection::Misaligned;
    }
  }
  if (deviceAccessible != nullptr) {
    for (const auto* set : {&binding.inputs(), &binding.outputs()}) {
      for (const auto& column : *set) {
        const auto& view = column.view.value();
        if (view.uniform) {
          // read on the host when a call is packed
          continue;
        }
        if (!deviceAccessible(view.base) ||
            (view.index != nullptr && !deviceAccessible(view.index))) {
          return GpuRejection::HostPointer;
        }
      }
    }
    for (const auto& matrix : binding.matrices()) {
      if (!deviceAccessible(matrix.base)) {
        return GpuRejection::HostPointer;
      }
    }
    for (const auto& block : binding.blocks()) {
      if (!deviceAccessible(block.base) ||
          (block.cellIndex != nullptr && !deviceAccessible(block.cellIndex))) {
        return GpuRejection::HostPointer;
      }
    }
    for (std::size_t i = 0; i < binding.states().size(); ++i) {
      const auto& state = binding.states()[i];
      if (binding.stateKept(i) &&
          (!deviceAccessible(state.base) ||
           (state.cellIndex != nullptr && !deviceAccessible(state.cellIndex)))) {
        return GpuRejection::HostPointer;
      }
    }
  }
  return GpuRejection::None;
}

std::uint64_t GpuLayout::fingerprint() const {
  std::uint64_t hash = 0xcbf29ce484222325ULL;
  hash = mix(hash, inputs.size());
  for (const auto type : inputs) {
    hash = mix(hash, static_cast<std::uint64_t>(type));
  }
  for (const bool perCell : inputPerCell) {
    hash = mix(hash, perCell ? 1 : 0);
  }
  for (const bool uniform : inputUniform) {
    hash = mix(hash, uniform ? 2 : 0);
  }
  hash = mix(hash, outputs.size());
  for (const auto type : outputs) {
    hash = mix(hash, static_cast<std::uint64_t>(type));
  }
  for (const bool perCell : outputPerCell) {
    hash = mix(hash, perCell ? 3 : 0);
  }
  hash = mix(hash, matrices.size());
  for (const auto type : matrices) {
    hash = mix(hash, static_cast<std::uint64_t>(type));
  }
  hash = mix(hash, stateStride);
  hash = mix(hash, blocks.size());
  for (const auto type : blocks) {
    hash = mix(hash, static_cast<std::uint64_t>(type));
  }
  hash = mix(hash, states);
  hash = mix(hash, grids.size());
  for (const auto type : grids) {
    hash = mix(hash, static_cast<std::uint64_t>(type) + 4);
  }
  hash = mix(hash, indirect ? 5 : 0);
  hash = mix(hash, failure ? 6 : 0);
  return hash;
}

std::size_t gpuArgumentBytes(const GpuLayout& layout) {
  // the fields of emitArgumentStruct(), 8 bytes each
  std::size_t fields = 0;
  for (std::size_t i = 0; i < layout.inputs.size(); ++i) {
    if (isUniform(layout, i)) {
      fields += 1;
    } else {
      fields += isPerCell(layout.inputPerCell, i) ? 6 : 3;
    }
  }
  for (std::size_t i = 0; i < layout.outputs.size(); ++i) {
    fields += isPerCell(layout.outputPerCell, i) ? 6 : 3;
  }
  fields += layout.matrices.size() + 4 * layout.blocks.size() + 5 * stateDescriptors(layout) +
            layout.grids.size() + (layout.failure ? 1 : 0) + 4;
  return fields * sizeof(std::uint64_t);
}

namespace {

/// The bytes of a record before the inputs of the point (emitFailureRecord()).
constexpr std::size_t FailureHeader = 2 * sizeof(std::uint32_t) + sizeof(std::uint64_t);

} // namespace

std::size_t gpuFailureBytes(const GpuLayout& layout) {
  return FailureHeader + std::max<std::size_t>(1, layout.inputs.size()) * sizeof(double);
}

std::optional<GpuFailure> gpuFailureOf(const std::vector<unsigned char>& record) {
  std::uint32_t failed = 0;
  if (record.size() < FailureHeader) {
    return std::nullopt;
  }
  std::memcpy(&failed, record.data(), sizeof(failed));
  if (failed == 0) {
    return std::nullopt;
  }
  GpuFailure failure;
  failure.check = static_cast<std::int32_t>(failed) - 1;
  std::uint64_t point = 0;
  std::memcpy(&point, record.data() + 2 * sizeof(std::uint32_t), sizeof(point));
  failure.point = static_cast<std::size_t>(point);
  failure.inputs.resize((record.size() - FailureHeader) / sizeof(double));
  std::memcpy(
      failure.inputs.data(), record.data() + FailureHeader, failure.inputs.size() * sizeof(double));
  return failure;
}

std::size_t gpuArgumentLimit(GpuTarget target) {
  // NOLINTNEXTLINE(concurrency-mt-unsafe)
  if (const char* env = std::getenv("SEISSOL_EXPR_GPU_ARGUMENT_LIMIT"); env != nullptr) {
    return static_cast<std::size_t>(std::strtoull(env, nullptr, 10));
  }
  return target == GpuTarget::OpenCl ? 1024 : 4096;
}

GpuLayout gpuLayoutOf(const Binding& binding) {
  GpuLayout layout;
  layout.inputs.reserve(binding.inputs().size());
  for (const auto& column : binding.inputs()) {
    layout.inputs.push_back(column.tableType);
    layout.inputPerCell.push_back(column.view.has_value() && !column.view->pointwise());
    layout.inputUniform.push_back(column.view.has_value() && column.view->uniform);
  }
  layout.outputs.reserve(binding.outputs().size());
  for (const auto& column : binding.outputs()) {
    layout.outputs.push_back(column.tableType);
    layout.outputPerCell.push_back(column.view.has_value() && !column.view->pointwise());
  }
  for (const auto& matrix : binding.matrices()) {
    layout.matrices.push_back(matrix.type);
  }
  for (const auto& block : binding.blocks()) {
    layout.blocks.push_back(block.type);
  }
  layout.states = binding.states().size();
  layout.stateStride = uniformStateStride(binding);
  return layout;
}

std::uint64_t uniformStateStride(const Binding& binding) {
  const auto& states = binding.states();
  if (states.size() < 2) {
    return 0;
  }
  const auto& first = states.front();
  const auto address = [](const void* base) { return reinterpret_cast<std::uintptr_t>(base); };
  if (address(states[1].base) <= address(first.base)) {
    return 0;
  }
  const std::uint64_t stride = address(states[1].base) - address(first.base);
  for (std::size_t i = 0; i < states.size(); ++i) {
    const auto& state = states[i];
    if (!binding.stateKept(i) || state.type != first.type ||
        state.pointsPerCell != first.pointsPerCell || state.cellStride != first.cellStride ||
        state.pointStride != first.pointStride || state.cellIndex != first.cellIndex ||
        address(state.base) != address(first.base) + i * stride) {
      return 0;
    }
  }
  return stride;
}

// a text to compile, as from the other emitters
// NOLINTNEXTLINE(modernize-use-string-view)
std::string emitGpuHostTrampoline(const GpuLayout& layout, const std::string& /*computeType*/) {
  // One line, and independent of the program: the struct is what carries the
  // shape now. That is the point of the change -- a caller of the kernel has
  // nothing left to get wrong about arity or order.
  if (layout.indirect) {
    // the two parameters of GpuArguments' indirect form: the address of the image, and the
    // dynamic fields
    return "extern \"C\" void seissol_expr_invoke(void** a) {\n"
           "  seissol_expr_run(*(const SeissolExprArgs* const*)a[0], "
           "*(SeissolExprDynamic*)a[1]);\n"
           "}\n";
  }
  return "extern \"C\" void seissol_expr_invoke(void** a) {\n"
         "  seissol_expr_run(*(SeissolExprArgs*)a[0]);\n"
         "}\n";
}

std::string emitGpuHostTrampolineFlat(const GpuLayout& layout, const std::string& computeType) {
  if (layout.indirect) {
    // the same two parameters as on the other targets
    return emitGpuHostTrampoline(layout, computeType);
  }
  // Generated from the layout because the flat form IS arity-dependent -- which
  // is exactly why the other targets do not use it.
  std::ostringstream out;
  out << "extern \"C\" void seissol_expr_invoke(const void** a) {\n  seissol_expr_run(\n";
  std::size_t k = 0;
  const auto arg = [&](const char* type) { out << "    *(" << type << "*)a[" << k++ << "]"; };
  for (std::size_t i = 0; i < layout.inputs.size(); ++i) {
    if (isUniform(layout, i)) {
      arg(("const " + computeType).c_str());
      out << ",\n";
      continue;
    }
    arg("const void* const");
    out << ", ";
    arg("const SeissolU64");
    out << ", ";
    arg("const SeissolU64");
    out << ",\n";
    if (isPerCell(layout.inputPerCell, i)) {
      arg("const SeissolU64");
      out << ", ";
      arg("const unsigned int* const");
      out << ", ";
      arg("const SeissolU64");
      out << ",\n";
    }
  }
  for (std::size_t i = 0; i < layout.outputs.size(); ++i) {
    arg("void* const");
    out << ", ";
    arg("const SeissolU64");
    out << ", ";
    arg("const SeissolU64");
    out << ",\n";
    if (isPerCell(layout.outputPerCell, i)) {
      arg("const SeissolU64");
      out << ", ";
      arg("const unsigned int* const");
      out << ", ";
      arg("const SeissolU64");
      out << ",\n";
    }
  }
  for (std::size_t i = 0; i < layout.matrices.size(); ++i) {
    arg("const void* const");
    out << ",\n";
  }
  for (std::size_t i = 0; i < layout.blocks.size(); ++i) {
    arg("const void* const");
    out << ", ";
    arg("const SeissolU64");
    out << ", ";
    arg("const SeissolU64");
    out << ", ";
    arg("const unsigned int* const");
    out << ",\n";
  }
  for (std::size_t i = 0; i < stateDescriptors(layout); ++i) {
    arg("void* const");
    out << ", ";
    arg("const SeissolU64");
    out << ", ";
    arg("const SeissolU64");
    out << ", ";
    arg("const SeissolU64");
    out << ", ";
    arg("const unsigned int* const");
    out << ",\n";
  }
  for (std::size_t i = 0; i < layout.grids.size(); ++i) {
    arg("SeissolExprGrid* const");
    out << ",\n";
  }
  if (layout.failure) {
    arg("SeissolExprFailure* const");
    out << ",\n";
  }
  out << "    *(" << computeType << "* const*)a[" << k++ << "],\n";
  arg("const SeissolU64");
  out << ", ";
  arg("const SeissolU64");
  out << ", ";
  arg("const SeissolU64");
  out << ");\n}\n";
  return out.str();
}

GpuArguments::GpuArguments(const Binding& binding,
                           const KernelArgs& args,
                           void* persistent,
                           void* ownState,
                           const std::vector<void*>& grids,
                           void* failure) {
  // The byte image of the emitted SeissolExprArgs, in declaration order. Every
  // field is eight bytes wide and eight-byte aligned, which is why a flat
  // append works and no padding has to be reasoned about: pointers are 64-bit
  // on every target this runs on, and the scalars are `unsigned long long` for
  // exactly that reason.
  std::size_t perCellColumns = 0;
  std::size_t uniformInputs = 0;
  for (const auto& column : binding.inputs()) {
    perCellColumns += column.view->pointwise() ? 0 : 1;
    uniformInputs += column.view->uniform ? 1 : 0;
  }
  for (const auto& column : binding.outputs()) {
    perCellColumns += column.view->pointwise() ? 0 : 1;
  }
  // one descriptor for the states where they lie alike (GpuLayout::stateStride)
  const std::uint64_t stateStride = uniformStateStride(binding);
  const std::size_t stateDescriptors = stateStride != 0 ? 1 : binding.states().size();
  const std::size_t fields =
      3 * (binding.inputs().size() - uniformInputs + binding.outputs().size()) + uniformInputs +
      3 * perCellColumns + binding.matrices().size() + 4 * binding.blocks().size() +
      5 * stateDescriptors + grids.size() + (failure != nullptr ? 1 : 0) + 4;
  image_.reserve(fields * sizeof(std::uint64_t));

  const auto appendPointer = [this](const void* value) {
    append(static_cast<const void*>(&value), sizeof(value));
  };
  const auto appendScalar = [this](std::uint64_t value) { append(&value, sizeof(value)); };

  for (std::size_t i = 0; i < binding.inputs().size(); ++i) {
    const auto& column = binding.inputs()[i];
    const void* base =
        (i < args.inputCount && args.inputs[i] != nullptr) ? args.inputs[i] : column.view->base;
    if (column.view->uniform) {
      // The value, read here and converted as Binding::gatherFrom converts it; a float is padded
      // to the eight bytes of a field (the struct declares the padding).
      const double value =
          readAsDouble(static_cast<const char*>(base) + column.view->byteOffset, column.tableType);
      if (binding.dataType() == ComputeType::F32) {
        const auto narrowed = static_cast<float>(value);
        append(&narrowed, sizeof(narrowed));
        image_.insert(image_.end(), sizeof(std::uint64_t) - sizeof(narrowed), 0);
      } else {
        append(&value, sizeof(value));
      }
      // it changes from call to call (a time, say): by value where the image lies on the device
      fields_.back().dynamic = true;
      continue;
    }
    appendPointer(base);
    appendScalar(column.view->byteStride);
    appendScalar(column.view->byteOffset);
    if (!column.view->pointwise()) {
      appendScalar(column.view->divisor);
      appendPointer(column.view->index);
      appendScalar(column.view->pointStride);
    }
  }
  for (std::size_t i = 0; i < binding.outputs().size(); ++i) {
    const auto& column = binding.outputs()[i];
    appendPointer((i < args.outputCount && args.outputs[i] != nullptr) ? args.outputs[i]
                                                                       : column.view->base);
    appendScalar(column.view->byteStride);
    appendScalar(column.view->byteOffset);
    if (!column.view->pointwise()) {
      appendScalar(column.view->divisor);
      appendPointer(column.view->index);
      appendScalar(column.view->pointStride);
    }
  }
  for (std::size_t i = 0; i < binding.matrices().size(); ++i) {
    const bool moved =
        i < args.matrixCount && args.matrices != nullptr && args.matrices[i] != nullptr;
    appendPointer(moved ? args.matrices[i] : binding.matrices()[i].base);
  }
  for (std::size_t i = 0; i < binding.blocks().size(); ++i) {
    const auto& block = binding.blocks()[i];
    const bool moved = i < args.blockCount && args.blocks != nullptr && args.blocks[i] != nullptr;
    appendPointer(moved ? args.blocks[i] : block.base);
    appendScalar(block.cellStride);
    appendScalar(block.modeStride);
    appendPointer(block.cellIndex);
  }
  // A state the table keeps where the call or the binding puts it; the others in `ownState`,
  // slot-major over the point set, like the Binding keeps them on the host.
  const std::size_t width =
      binding.states().empty() || binding.states().front().type == reader::scripting::DataType::F64
          ? sizeof(double)
          : sizeof(float);
  const auto baseOf = [&](std::size_t i) -> const void* {
    const bool moved = i < args.stateCount && args.states != nullptr && args.states[i] != nullptr;
    return moved ? args.states[i] : binding.states()[i].base;
  };
  if (stateStride != 0) {
    // the bases of the call lie as those of the binding: at the same distance
    const auto first = reinterpret_cast<std::uintptr_t>(baseOf(0));
    for (std::size_t i = 1; i < binding.states().size(); ++i) {
      if (reinterpret_cast<std::uintptr_t>(baseOf(i)) != first + i * stateStride) {
        throw std::invalid_argument("expr: the states of a call do not lie " +
                                    std::to_string(stateStride) +
                                    " bytes apart, as those the kernel was made for");
      }
    }
    const auto& state = binding.states().front();
    appendPointer(baseOf(0));
    appendScalar(state.pointsPerCell);
    appendScalar(state.cellStride);
    appendScalar(state.pointStride);
    appendPointer(state.cellIndex);
  }
  for (std::size_t i = 0; stateStride == 0 && i < binding.states().size(); ++i) {
    const auto& state = binding.states()[i];
    if (binding.stateKept(i)) {
      appendPointer(baseOf(i));
    } else {
      appendPointer(ownState == nullptr
                        ? nullptr
                        : static_cast<char*>(ownState) + i * binding.numPoints() * width);
    }
    appendScalar(state.pointsPerCell);
    appendScalar(state.cellStride);
    appendScalar(state.pointStride);
    appendPointer(state.cellIndex);
  }
  for (const void* grid : grids) {
    appendPointer(grid);
  }
  if (failure != nullptr) {
    appendPointer(failure);
  }
  appendPointer(persistent);
  appendScalar(binding.numPoints());
  appendScalar(args.first);
  fields_.back().dynamic = true;
  appendScalar(args.count);
  fields_.back().dynamic = true;

  // cuLaunchKernel wants an array of pointers TO the arguments. There is now
  // exactly one argument, so exactly one entry.
  pointers_.push_back(image_.data());
}

GpuArguments::GpuArguments(Indirect /*tag*/,
                           const void* staticImage,
                           const std::vector<unsigned char>& dynamic) {
  // two parameters: the address of the image where the kernel runs, and the dynamic fields
  image_.reserve(sizeof(staticImage) + dynamic.size());
  append(static_cast<const void*>(&staticImage), sizeof(staticImage));
  append(dynamic.data(), dynamic.size());
  pointers_.push_back(image_.data() + fields_[0].offset);
  pointers_.push_back(image_.data() + fields_[1].offset);
}

std::vector<unsigned char> GpuArguments::staticImage() const {
  std::vector<unsigned char> image = image_;
  for (const auto& field : fields_) {
    if (field.dynamic) {
      // a float value keeps its padding to the eight bytes of a field, which is zero anyway
      std::fill_n(image.begin() + static_cast<std::ptrdiff_t>(field.offset),
                  sizeof(std::uint64_t),
                  static_cast<unsigned char>(0));
    }
  }
  return image;
}

std::vector<unsigned char> GpuArguments::dynamicImage() const {
  std::vector<unsigned char> dynamic;
  for (const auto& field : fields_) {
    if (field.dynamic) {
      // eight bytes per field, as SeissolExprDynamic declares them (a float with its padding)
      const auto* begin = image_.data() + field.offset;
      dynamic.insert(dynamic.end(), begin, begin + sizeof(std::uint64_t));
    }
  }
  return dynamic;
}

void GpuArguments::append(const void* value, std::size_t bytes) {
  const auto* source = static_cast<const unsigned char*>(value);
  fields_.push_back(Field{.offset = image_.size(), .size = bytes});
  image_.insert(image_.end(), source, source + bytes);
}

std::string emitGpuSource(const Program& program,
                          const LoweredProgram& lowered,
                          const GpuLayout& layout,
                          GpuTarget target) {
  // the type the data moves in: the accessors, the uniform values, the states and the hoisted
  // values; the instructions compute in theirs
  const std::string computeType = codegen::typeName(lowered.dataType());
  if (codegen::failsPoints(lowered.run()) && !layout.failure) {
    throw std::invalid_argument("expr: the program checks its points, but the layout of its kernel "
                                "has no record for one that does not meet a check");
  }

  // Every thread computes one point, so the lanes of one cell read the same block coefficient in
  // the same step: a broadcast rather than a gather, with no shared memory involved.
  codegen::ContractAddressing contract;
  for (const auto& matrix : program.matrices()) {
    contract.shapes.push_back(matrix.shape);
  }
  for (const auto type : layout.matrices) {
    contract.matrixTypes.emplace_back(codegen::elementTypeName(type));
  }
  for (const auto type : layout.blocks) {
    contract.blockTypes.emplace_back(codegen::elementTypeName(type));
  }
  contract.point = "p";
  contract.indexType = "SeissolU64";
  contract.global = globalQualifier(target);
  contract.matrix = gpuMatrix;
  contract.blockBase = gpuBlockBase;
  contract.cellStride = gpuCellStride;
  contract.modeStride = gpuModeStride;
  contract.cellIndex = gpuCellIndex;

  std::ostringstream out;
  emitPrologue(out, target);
  emitAccessors(out, layout, computeType, target);
  emitGridSampling(out, lowered, layout, target);
  emitPercentiles(out, lowered, target);
  emitFailureRecord(out, layout, target);
  emitArgumentStruct(out, layout, computeType, target);
  if (layout.indirect) {
    emitDynamicStruct(out, layout, computeType);
  }
  if (lowered.hasPrecompute()) {
    emitStage(out,
              "seissol_expr_precompute",
              lowered.precompute(),
              lowered.operands(),
              layout,
              computeType,
              target,
              contract);
  }
  emitStage(out,
            "seissol_expr_run",
            lowered.run(),
            lowered.operands(),
            layout,
            computeType,
            target,
            contract);
  return out.str();
}

} // namespace seissol::expr
