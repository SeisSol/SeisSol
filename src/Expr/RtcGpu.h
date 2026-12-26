// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_SRC_EXPR_RTCGPU_H_
#define SEISSOL_SRC_EXPR_RTCGPU_H_

// Source generation for the device backends.
//
// WHAT IS DIFFERENT FROM THE CPU BACKEND, and it is not the arithmetic. That
// comes from codegen::emitStageBody, the same text RtcCpu emits, from the same
// table the interpreter evaluates.
//
// What differs is the DATA PATH. RtcCpu gathers a tile on the host and hands
// the kernel a dense buffer; a device kernel cannot, because the gather runs
// through DataEntry::accessor, which is a std::function -- not slow on a GPU,
// but impossible. So the emitted kernel reads DataTable::StridedView directly:
// each column arrives as a base pointer plus a byte stride and offset, and the
// element type is baked in at generation time so no per-point type dispatch
// survives into the kernel.
//
// WHY TYPES ARE BAKED BUT STRIDES ARE NOT. A type switch per point would cost
// more than the arithmetic, so it has to disappear at generation time -- which
// means the column TYPES belong in the kernel cache key. Strides and offsets do
// not: they are scalars the kernel reads once per thread, and baking them would
// give one kernel per binding layout instead of one per program, for no
// measurable gain.
//
// WHAT IS DELIBERATELY NOT HERE. The NVRTC/HIPRTC driver layer. This header
// produces a string and answers whether a program can be compiled at all; it
// pulls in no vendor headers, so it builds and is testable everywhere -- and
// the emitted source can be compiled and RUN on the host, which is how its
// arithmetic is checked against the interpreter without a device.
//
// CHECKS. A kernel cannot end the run where a point does not meet a check of the
// program, so it leaves a record of it in device memory (GpuLayout::failure): which
// check it is, the point and its inputs. The first such point of all threads claims
// the record, with one atomic operation, and the others leave it; a point that meets
// the checks pays a comparison for each. The host asks for the record when the work
// on the device is done (Kernel::reportFailures(), reportDeviceFailures()), and the
// message is the one of the interpreter.

#include "Expr/Backend.h"
#include "Expr/Binding.h"
#include "Expr/Lower.h"
#include "Expr/Program.h"
#include "Reader/Datafield/Grid.h"
#include "Reader/Datafield/Interpolation.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <optional>
#include <string>
#include <vector>

namespace seissol::expr {

/// The threads of a block (CUDA, HIP) or of a work-group (OpenCL) of every kernel: the bound its
/// source declares (__launch_bounds__, reqd_work_group_size), which the launch uses. Small, so that
/// the few hundred points of the faces of a boundary spread over several multiprocessors, and two
/// warps of NVIDIA or one wavefront of AMD, so that a block is never a fraction of one.
inline constexpr unsigned GpuBlockSize = 64;

/// The macro whose value an OpenCL kernel takes as the width of its sub-groups, where it is defined
/// (intel_reqd_sub_group_size). The driver defines it, as the smallest width of the device, for a
/// kernel that does not build at the width the compiler chose: on an Intel GPU, the scratch space
/// of a thread holds the private memory of all its lanes, which a kernel with large arrays (the
/// medians over 180 angles of RotD50) exceeds at SIMD32 with an older compiler.
inline constexpr const char* OpenClSubGroupSize = "SEISSOL_EXPR_SUB_GROUP_SIZE";

enum class GpuTarget : std::uint8_t {
  Cuda,
  Hip,
  /// OpenCL C, for Intel.
  ///
  /// The SOURCE language, not the runtime. It is enqueued through SYCL's
  /// kernel_compiler extension on SeisSol's existing sycl::queue rather than
  /// through raw OpenCL, because raw OpenCL would need get_native<opencl>() on
  /// the queue -- which fails on a Level Zero backend, i.e. the normal case on
  /// an Intel GPU.
  ///
  /// OpenCL C rather than SYCL source, although the extension accepts both,
  /// because the extension itself is experimental and its own specification
  /// says shipping software should not depend on it. Keeping the source in the
  /// stable half means that if the extension changes, or is replaced by raw
  /// OpenCL or a SPIR-V path, only the enqueue moves.
  OpenCl
};

/// Whether `target` takes its arguments as one by-value struct (CUDA, HIP) or
/// as a flat parameter list (OpenCL).
///
/// Not a style choice. OpenCL C does not portably allow pointers inside a
/// struct passed as a KERNEL argument, so that target has to spell the
/// parameters out -- and its enqueue is clSetKernelArg per index anyway, which
/// wants exactly that. GpuArguments produces both views from one packing.
[[nodiscard]] bool usesArgumentStruct(GpuTarget target);

/// Why a program cannot go to a device backend. Reported rather than returned
/// as a bare bool, because "fell back to the interpreter" without a reason is
/// the kind of log line nobody acts on.
enum class GpuRejection : std::uint8_t {
  None,
  /// Samples a data grid whose backend keeps no array in memory (Grid::arrayView()), so there is
  /// nothing to copy to the device; or looks one up with other coordinates or components than it
  /// has. Decided where the grids are known (makeRtcGpuKernel), not by gpuRejection().
  Lookup,
  /// A column was bound with bindComputed, so there is no address arithmetic
  /// behind it and the kernel has nothing to read.
  ComputedColumn,
  /// The point set had to be reordered to make the groups contiguous, and the
  /// permutation lives in host memory. Refused rather than silently ignored:
  /// evaluating the unpermuted order would put results on the wrong points.
  Permuted,
  /// Declares state with a non-zero initial value.
  ///
  /// Persistent slots as such are fine: hoisting is precisely what a
  /// material-dependent boundary condition needs, since wave speeds are
  /// time-independent and recomputing them every step is most of the work
  /// (measured: 114 weighted ops per point against 54 when hoisted). The device
  /// buffer is zeroed on allocation and the precompute stage writes the hoisted
  /// slots, so hoisting needs nothing else. What is missing is a fill for
  /// declared state whose initial value is not zero; that wants a small kernel.
  StatefulProgram,
  /// At least one base pointer is not device-accessible.
  HostPointer,
  /// A column's stride or offset is not a whole number of its own elements.
  ///
  /// The device kernel loads through a typed pointer, which is undefined on a
  /// misaligned address -- and on a GPU that is a fault or a silently wrong
  /// value, not a slow path. Every DataTable bind form produces element
  /// multiples (bindView by construction, bindMemberView because a member is
  /// aligned within its struct), so this cannot trigger for anything the ABI
  /// itself builds; it is here because the check is two comparisons and the
  /// alternative is an invariant that only holds by argument.
  Misaligned
};

[[nodiscard]] const char* describe(GpuRejection rejection);

/// Whether this program and binding can be evaluated on a device, and why not.
///
/// `deviceAccessible` answers whether a base pointer is reachable from the
/// device. It is a callback rather than a flag on the binding because only the
/// runtime can answer it -- cudaPointerGetAttributes and its equivalents in HIP
/// and SYCL -- and asking the consumer to declare it would turn a wrong
/// declaration into a fault inside the kernel. Pass nullptr to skip the check,
/// which is what a codegen test wants.
[[nodiscard]] GpuRejection gpuRejection(const Program& program,
                                        const LoweredProgram& lowered,
                                        const Binding& binding,
                                        const std::function<bool(const void*)>& deviceAccessible);

/// One column's element type and role, in Binding slot order, and the element
/// types of the matrices and blocks of the contractions. Part of the kernel cache
/// key: the types are baked into the emitted source.
struct GpuLayout {
  std::vector<reader::scripting::DataType> inputs;
  /// Per input: whether it is laid out per cell (StridedView::divisor, index and pointStride),
  /// which it reads through three more fields.
  std::vector<bool> inputPerCell;
  /// Per input: whether it is uniform (StridedView::uniform), i.e. one value in the compute type,
  /// passed by value in place of a base, a stride and an offset.
  std::vector<bool> inputUniform;
  std::vector<reader::scripting::DataType> outputs;
  /// Per output: whether it is laid out per cell, as for the inputs.
  std::vector<bool> outputPerCell;
  std::vector<reader::scripting::DataType> matrices;
  std::vector<reader::scripting::DataType> blocks;
  /// The declared states, each read and written through its base, its cell and point strides,
  /// its points per cell and its cell index -- in the compute type.
  std::size_t states{0};
  /// Where the states lie alike (uniformStateStride()): the bytes from one state to the next. The
  /// kernel then takes one descriptor for them all, finds the place of a point in them once, and
  /// each state at a constant offset from there -- not five fields, a division and a load of the
  /// cell index per state and access, which hundreds of states pay many times over. 0 otherwise.
  std::uint64_t stateStride{0};
  /// Per grid of the program (by GridId), the type of the elements of its array; the kernel reads
  /// it through a codegen::GridDescriptor. Its scheme, boundary mode and dimensions are those of
  /// the program. Empty for a program that samples none; gpuLayoutOf() leaves it so, since a
  /// binding does not know the grids -- whoever resolves them in the store fills it in.
  std::vector<reader::datafield::ElementType> grids;
  /// Whether the program checks its points (Program::checks()): the kernel then takes the address
  /// of a record of gpuFailureBytes() on the device, which the first point that does not meet a
  /// check fills in. gpuLayoutOf() leaves it false, since a binding does not know the checks.
  bool failure{false};
  /// Whether the kernel takes its arguments through device memory: a pointer at the image of the
  /// fields that stay from call to call (GpuArguments::staticImage()), and those that change by
  /// value (SeissolExprDynamic: the values of the uniform inputs, first and count). For an image
  /// larger than the target passes by value (gpuArgumentLimit()) -- 5 fields per state make a
  /// program with a few hundred states 15 KB, where OpenCL on Intel takes 2 KB. Decided where the
  /// kernel is made; gpuLayoutOf() leaves it false.
  bool indirect{false};

  [[nodiscard]] std::uint64_t fingerprint() const;
};

[[nodiscard]] GpuLayout gpuLayoutOf(const Binding& binding);

/// The bytes from one state of `binding` to the next where they lie alike, 0 otherwise: two or more
/// states, all kept in the table, of one type, with the same points per cell, cell and point
/// strides and cell index, each the same number of bytes after the one before -- as the derived
/// outputs keep theirs, one block per element (DerivedStateLayout). A call then passes the bases
/// of its states at that distance as well (GpuArguments).
[[nodiscard]] std::uint64_t uniformStateStride(const Binding& binding);

/// The bytes of the argument image of a kernel of `layout` (SeissolExprArgs): 8 per field.
[[nodiscard]] std::size_t gpuArgumentBytes(const GpuLayout& layout);

/// The bytes of the record of a kernel of `layout` with checks (SeissolExprFailure), which has to
/// be zero when a kernel first runs: the check, counted from 1, in 4 bytes and 4 of padding, the
/// point in 8, and a binary64 per input.
[[nodiscard]] std::size_t gpuFailureBytes(const GpuLayout& layout);

/// What such a record holds of a point that does not meet a check: the check (the index in
/// Program::checks()), the point, and its inputs in the order of Program::inputs(), as the kernel
/// reads them once it has written the point -- an input in the memory of an output is the value
/// written.
struct GpuFailure {
  std::int32_t check{0};
  std::size_t point{0};
  std::vector<double> inputs;
};

/// The point in the record `record` of gpuFailureBytes(); none where every point met the checks.
[[nodiscard]] std::optional<GpuFailure> gpuFailureOf(const std::vector<unsigned char>& record);

/// The largest argument image a kernel of `target` takes by value; a larger one goes through
/// device memory (GpuLayout::indirect). 4096 bytes for CUDA and HIP, as every version of either
/// takes, and 1024 for OpenCL, the least a device has to take (Intel's GPUs take 2048). The
/// variable SEISSOL_EXPR_GPU_ARGUMENT_LIMIT overrides it, in bytes: 0 sends every kernel's
/// arguments through device memory, which tests the path on any device.
[[nodiscard]] std::size_t gpuArgumentLimit(GpuTarget target);

/// Kernel parameters, packed in the order emitGpuSource declares them.
///
/// This exists so the packing order is stated ONCE. The emitted signature is
/// generated, so its arity depends on the program -- a driver that spelled the
/// order out by hand would be a second description of a generated thing, and
/// the failure mode is silent: parameters land one slot over, the count becomes
/// a pointer, and the kernel writes nothing at all rather than crashing.
///
/// The layout matches cuLaunchKernel's kernelParams: each entry POINTS AT an
/// argument value, and the values live in this object, so it has to outlive the
/// launch. Since the kernel takes a single by-value struct, there is exactly
/// one entry and this object holds that struct's byte image.
class GpuArguments {
  public:
  /// `persistent` holds the hoisted values and `ownState` the states the table does not keep,
  /// slot-major over the point set; either may be null when there is nothing in it. `grids` are
  /// the descriptors of the grids of the program (codegen::GridDescriptor, by GridId; one per entry
  /// of GpuLayout::grids), and `failure` the record of a kernel with checks (GpuLayout::failure),
  /// null for one without, where the kernel runs.
  GpuArguments(const Binding& binding,
               const KernelArgs& args,
               void* persistent,
               void* ownState = nullptr,
               const std::vector<void*>& grids = {},
               void* failure = nullptr);

  /// The cuLaunchKernel view: one entry, pointing at the argument struct.
  [[nodiscard]] void** data() { return pointers_.data(); }
  [[nodiscard]] std::size_t size() const { return pointers_.size(); }

  /// The clSetKernelArg view: one entry per parameter, in declaration order.
  /// Same bytes, same order -- the two views cannot disagree because there is
  /// one packing behind them.
  [[nodiscard]] std::size_t fieldCount() const { return fields_.size(); }
  [[nodiscard]] const void* fieldData(std::size_t index) const {
    return image_.data() + fields_[index].offset;
  }
  [[nodiscard]] std::size_t fieldSize(std::size_t index) const { return fields_[index].size; }

  /// For a kernel that takes its arguments through device memory (GpuLayout::indirect): the image
  /// with the fields that change from call to call zeroed (the values of the uniform inputs, first
  /// and count), so that equal images mean equal fields for the device copy; and those fields, in
  /// their order, as SeissolExprDynamic lays them out (8 bytes each).
  [[nodiscard]] std::vector<unsigned char> staticImage() const;
  [[nodiscard]] std::vector<unsigned char> dynamicImage() const;

  /// The arguments of such a kernel: the address of the static image where the kernel runs, and
  /// the dynamic fields by value -- two parameters, in both views.
  struct Indirect {};
  GpuArguments(Indirect /*tag*/,
               const void* staticImage,
               const std::vector<unsigned char>& dynamic);

  GpuArguments(const GpuArguments&) = delete;
  GpuArguments& operator=(const GpuArguments&) = delete;
  GpuArguments(GpuArguments&&) = delete;
  GpuArguments& operator=(GpuArguments&&) = delete;
  ~GpuArguments() = default;

  private:
  void append(const void* value, std::size_t bytes);

  /// The by-value struct's byte image. pointers_ points into it, so it is
  /// reserved up front and never grown afterwards.
  struct Field {
    std::size_t offset{0};
    std::size_t size{0};
    /// changes from call to call: the value of a uniform input, first or count
    bool dynamic{false};
  };

  std::vector<unsigned char> image_;
  std::vector<Field> fields_;
  std::vector<void*> pointers_;
};

/// The kernel source. Emits `seissol_expr_run`, and `seissol_expr_precompute`
/// only when the lowering has a precompute stage. Throws std::invalid_argument for a program
/// with checks whose layout has no record for them (GpuLayout::failure).
[[nodiscard]] std::string emitGpuSource(const Program& program,
                                        const LoweredProgram& lowered,
                                        const GpuLayout& layout,
                                        GpuTarget target);

/// A `void**`-taking wrapper around the kernel, generated from the same layout
/// as the signature.
///
/// The driver launches through cuLaunchKernel, which unpacks the array itself;
/// this is for anything that has to CALL the kernel as an ordinary function --
/// notably the test that compiles the emitted source for the host and checks it
/// against the interpreter. Generating it from the layout is the point: a
/// hand-written caller would encode the argument order a second time, which is
/// exactly what GpuArguments exists to avoid.
[[nodiscard]] std::string emitGpuHostTrampoline(const GpuLayout& layout,
                                                const std::string& computeType);

/// The same, for the flat-parameter targets: takes an array of POINTERS to the
/// parameter values, which is what GpuArguments' field view hands out and what
/// clSetKernelArg consumes one at a time.
[[nodiscard]] std::string emitGpuHostTrampolineFlat(const GpuLayout& layout,
                                                    const std::string& computeType);

} // namespace seissol::expr

#endif // SEISSOL_SRC_EXPR_RTCGPU_H_
