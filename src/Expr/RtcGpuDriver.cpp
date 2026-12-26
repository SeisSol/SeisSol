// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#include "Expr/RtcGpuDriver.h"

#include "Expr/Backend.h"
#include "Expr/Binding.h"
#include "Expr/Codegen.h"
#include "Expr/Cost.h"
#include "Expr/Expand.h"
#include "Expr/Lower.h"
#include "Expr/Program.h"
#include "Expr/Record.h"
#include "Expr/RtcGpu.h"
#include "Reader/Datafield/Grid.h"
#include "Reader/Datafield/Interpolation.h"
#include "Reader/Scripting/DataTable.h"
#include "utils/logger.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <functional>
#include <map>
#include <memory>
#include <mutex>
#include <optional>
#include <sstream>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#if defined(SEISSOL_EXPR_HAVE_NVRTC)
#include <cuda.h>
#include <nvrtc.h>
#endif

#if defined(SEISSOL_EXPR_HAVE_HIPRTC)
#include <hip/hip_runtime.h>
#include <hip/hiprtc.h>
#endif

#if defined(SEISSOL_EXPR_HAVE_SYCL)
#include <sycl/sycl.hpp>
#endif

namespace seissol::expr {

namespace {

namespace df = reader::datafield;
using reader::scripting::DataTable;

/// A loaded kernel, in whichever driver's terms. Held as an opaque pair so the
/// cache and the Kernel below are the same code for both vendors -- the two
/// APIs differ in spelling far more than in shape.
struct DeviceFunction {
  void* module{nullptr};
  void* function{nullptr};
  /// Null when the lowering has no precompute stage.
  void* precompute{nullptr};
  [[nodiscard]] bool valid() const { return function != nullptr; }
};

struct CacheKey {
  std::uint64_t program{0};
  std::uint64_t lowering{0};
  std::uint64_t layout{0};
  GpuTarget target{GpuTarget::Cuda};
  ComputeType type{ComputeType::F64};
  std::string arch;
  /// computed as written (BackendOptions::strict)
  bool strict{false};

  bool operator<(const CacheKey& other) const {
    return std::tie(program, lowering, layout, target, type, arch, strict) <
           std::tie(other.program,
                    other.lowering,
                    other.layout,
                    other.target,
                    other.type,
                    other.arch,
                    other.strict);
  }
};

std::mutex& cacheMutex() {
  static std::mutex mutex;
  return mutex;
}

std::map<CacheKey, DeviceFunction>& cache() {
  static std::map<CacheKey, DeviceFunction> functions;
  return functions;
}

// --- launch geometry ---------------------------------------------------------

constexpr unsigned DefaultBlockSize = GpuBlockSize;

/// The grid is capped rather than sized to the point count, because the emitted
/// kernel is a grid-stride loop: a short range still uses every thread it is
/// given, and a long one does not need a block per point. The cap keeps a
/// per-face launch from asking for a grid of one block per node.
constexpr unsigned MaxBlocks = 16384;

[[maybe_unused]] unsigned blocksFor(std::size_t count) {
  if (count == 0) {
    return 0;
  }
  const auto needed = static_cast<unsigned>((count + DefaultBlockSize - 1) / DefaultBlockSize);
  return needed < MaxBlocks ? needed : MaxBlocks;
}

/// Why the driver did not start a kernel, of which the caller learns only that it did not: `error`
/// by the name of the driver, and the local memory of the kernel. A large program can fail for it,
/// since what does not fit into the registers takes it once for every thread that the device can
/// run at a time.
[[maybe_unused]] void logLaunchFailure(const char* error, int localBytes) {
  logWarning()
      << "expr: the driver did not start a kernel:" << (error == nullptr ? "unknown error" : error)
      << "; the kernel takes" << localBytes
      << "bytes of local memory per thread, for all threads that the device runs at a time.";
}

// --- vendor layer ------------------------------------------------------------
//
// Everything below is the only part of the device path that cannot be tested
// without hardware. It is deliberately thin: compile a string, load it, launch
// it. The arithmetic, the argument packing and the rejection rules all sit in
// RtcGpu.cpp, where a host test covers them.

#if defined(SEISSOL_EXPR_HAVE_NVRTC)

bool ensureContext() {
  // The driver API needs a current context, and SeisSol's device layer creates
  // one through the runtime API. Retaining the primary context here rather than
  // creating our own keeps the module in the same context as the buffers the
  // kernel will read.
  static bool initialised = false;
  if (!initialised) {
    if (cuInit(0) != CUDA_SUCCESS) {
      return false;
    }
    initialised = true;
  }
  CUcontext current = nullptr;
  if (cuCtxGetCurrent(&current) == CUDA_SUCCESS && current != nullptr) {
    return true;
  }
  CUdevice device = 0;
  CUcontext primary = nullptr;
  if (cuDeviceGet(&device, 0) != CUDA_SUCCESS ||
      cuDevicePrimaryCtxRetain(&primary, device) != CUDA_SUCCESS ||
      cuCtxSetCurrent(primary) != CUDA_SUCCESS) {
    return false;
  }
  return true;
}

DeviceFunction
    compileCuda(const std::string& source, const std::string& arch, const std::string& dumpName) {
  DeviceFunction loaded;
  if (!ensureContext()) {
    logWarning() << "expr: no usable CUDA context; not using the compiled device backend.";
    return loaded;
  }

  nvrtcProgram program = nullptr;
  if (nvrtcCreateProgram(&program, source.c_str(), "seissol_expr.cu", 0, nullptr, nullptr) !=
      NVRTC_SUCCESS) {
    return loaded;
  }

  // Without contraction by the compiler: the source holds the fused multiply-adds
  // (LowerOptions::contract), which the interpreter computes to the same bits. A compiler would
  // place them anew with every version, and where it computes a sum twice, for two of its uses, may
  // contract one of the two only. Division and square root are correctly rounded by NVRTC's
  // default (--prec-div, --prec-sqrt).
  const std::string archOption = "--gpu-architecture=compute_" + arch;
  const std::vector<const char*> optionList = {
      archOption.c_str(), "--std=c++17", "--fmad=false", "-default-device"};

  const nvrtcResult compiled =
      nvrtcCompileProgram(program, static_cast<int>(optionList.size()), optionList.data());
  if (compiled != NVRTC_SUCCESS) {
    std::size_t logSize = 0;
    nvrtcGetProgramLogSize(program, &logSize);
    std::string log(logSize, '\0');
    nvrtcGetProgramLog(program, log.data());
    // The log is the only thing that makes this diagnosable, and a generated
    // source is exactly the case where "it did not compile" is useless on its
    // own.
    logWarning() << "expr: NVRTC rejected the generated kernel:\n" << log.c_str();
    nvrtcDestroyProgram(&program);
    return loaded;
  }

  std::size_t ptxSize = 0;
  nvrtcGetPTXSize(program, &ptxSize);
  std::string ptx(ptxSize, '\0');
  nvrtcGetPTX(program, ptx.data());
  nvrtcDestroyProgram(&program);
  codegen::dump(dumpName + ".ptx", ptx);

  CUmodule module = nullptr;
  if (cuModuleLoadData(&module, ptx.c_str()) != CUDA_SUCCESS) {
    logWarning() << "expr: could not load the generated PTX module.";
    return loaded;
  }
  CUfunction function = nullptr;
  // extern "C" in the emitted source, so the name is not mangled and no
  // nvrtcAddNameExpression round trip is needed.
  if (cuModuleGetFunction(&function, module, "seissol_expr_run") != CUDA_SUCCESS) {
    cuModuleUnload(module);
    logWarning() << "expr: the generated module has no seissol_expr_run.";
    return loaded;
  }
  loaded.module = module;
  loaded.function = function;
  // Optional: only emitted when the lowering has a precompute stage.
  CUfunction precompute = nullptr;
  if (cuModuleGetFunction(&precompute, module, "seissol_expr_precompute") == CUDA_SUCCESS) {
    loaded.precompute = precompute;
  }
  return loaded;
}

void* allocCuda(std::size_t bytes) {
  CUdeviceptr pointer = 0;
  if (bytes == 0 || cuMemAlloc(&pointer, bytes) != CUDA_SUCCESS) {
    return nullptr;
  }
  // Zeroed, which is what makes hoisting work with no further ceremony: the
  // precompute stage writes every hoisted slot before anything reads one, and
  // zero-initialised declared state needs nothing more.
  cuMemsetD8(pointer, 0, bytes);
  return reinterpret_cast<void*>(pointer);
}

void freeCuda(void* pointer) {
  if (pointer != nullptr) {
    cuMemFree(reinterpret_cast<CUdeviceptr>(pointer));
  }
}

bool launchCuda(void* entry, GpuArguments& args, std::size_t count, void* stream) {
  const unsigned blocks = blocksFor(count);
  if (blocks == 0 || entry == nullptr) {
    return blocks == 0;
  }
  auto* function = static_cast<CUfunction>(entry);
  const CUresult result = cuLaunchKernel(function,
                                         blocks,
                                         1,
                                         1,
                                         DefaultBlockSize,
                                         1,
                                         1,
                                         0,
                                         static_cast<CUstream>(stream),
                                         args.data(),
                                         nullptr);
  if (result != CUDA_SUCCESS) {
    const char* error = nullptr;
    cuGetErrorName(result, &error);
    int bytes = 0;
    cuFuncGetAttribute(&bytes, CU_FUNC_ATTRIBUTE_LOCAL_SIZE_BYTES, function);
    logLaunchFailure(error, bytes);
  }
  return result == CUDA_SUCCESS;
}

bool copyToCuda(void* target, const void* source, std::size_t bytes) {
  return ensureContext() &&
         cuMemcpyHtoD(reinterpret_cast<CUdeviceptr>(target), source, bytes) == CUDA_SUCCESS;
}

bool copyFromCuda(void* target, const void* source, std::size_t bytes) {
  return ensureContext() &&
         cuMemcpyDtoH(target, reinterpret_cast<CUdeviceptr>(source), bytes) == CUDA_SUCCESS;
}

/// The work of all streams of the device, which those of SeisSol are, done.
bool synchronizeCuda() { return ensureContext() && cuCtxSynchronize() == CUDA_SUCCESS; }

/// Whether the work given to `stream` is recorded into a graph, and has not run when a call
/// returns.
bool recordedCuda(void* stream) {
  CUstreamCaptureStatus status = CU_STREAM_CAPTURE_STATUS_NONE;
  return cuStreamIsCapturing(static_cast<CUstream>(stream), &status) == CUDA_SUCCESS &&
         status != CU_STREAM_CAPTURE_STATUS_NONE;
}

bool deviceAccessibleCuda(const void* pointer) {
  // Checked rather than declared. A consumer that got this wrong would not get
  // a diagnostic but a fault inside the kernel, and the pointer is the one
  // thing the runtime can answer authoritatively.
  CUmemorytype kind{};
  const CUresult result = cuPointerGetAttribute(
      &kind, CU_POINTER_ATTRIBUTE_MEMORY_TYPE, reinterpret_cast<CUdeviceptr>(pointer));
  if (result != CUDA_SUCCESS) {
    return false;
  }
  return kind == CU_MEMORYTYPE_DEVICE || kind == CU_MEMORYTYPE_UNIFIED;
}

#endif // SEISSOL_EXPR_HAVE_NVRTC

#if defined(SEISSOL_EXPR_HAVE_HIPRTC)

DeviceFunction compileHip(const std::string& source, const std::string& arch) {
  DeviceFunction loaded;

  hiprtcProgram program = nullptr;
  if (hiprtcCreateProgram(&program, source.c_str(), "seissol_expr.hip", 0, nullptr, nullptr) !=
      HIPRTC_SUCCESS) {
    return loaded;
  }

  // Without an architecture, HIPRTC compiles for the current device, which is the one the kernel
  // runs on.
  const std::string archOption = "--offload-arch=" + arch;
  // without contraction by the compiler, as on CUDA; division and square root in binary32 are
  // correctly rounded by HIP's default
  std::vector<const char*> optionList = {"--std=c++17", "-ffp-contract=off"};
  if (!arch.empty()) {
    optionList.push_back(archOption.c_str());
  }

  const hiprtcResult compiled =
      hiprtcCompileProgram(program, static_cast<int>(optionList.size()), optionList.data());
  if (compiled != HIPRTC_SUCCESS) {
    std::size_t logSize = 0;
    hiprtcGetProgramLogSize(program, &logSize);
    std::string log(logSize, '\0');
    hiprtcGetProgramLog(program, log.data());
    logWarning() << "expr: HIPRTC rejected the generated kernel:\n" << log.c_str();
    hiprtcDestroyProgram(&program);
    return loaded;
  }

  std::size_t codeSize = 0;
  hiprtcGetCodeSize(program, &codeSize);
  std::string code(codeSize, '\0');
  hiprtcGetCode(program, code.data());
  hiprtcDestroyProgram(&program);

  hipModule_t module = nullptr;
  if (hipModuleLoadData(&module, code.data()) != hipSuccess) {
    logWarning() << "expr: could not load the generated HIP module.";
    return loaded;
  }
  hipFunction_t function = nullptr;
  if (hipModuleGetFunction(&function, module, "seissol_expr_run") != hipSuccess) {
    hipModuleUnload(module);
    logWarning() << "expr: the generated module has no seissol_expr_run.";
    return loaded;
  }
  loaded.module = module;
  loaded.function = function;
  hipFunction_t precompute = nullptr;
  if (hipModuleGetFunction(&precompute, module, "seissol_expr_precompute") == hipSuccess) {
    loaded.precompute = precompute;
  }
  return loaded;
}

void* allocHip(std::size_t bytes) {
  void* pointer = nullptr;
  if (bytes == 0 || hipMalloc(&pointer, bytes) != hipSuccess) {
    return nullptr;
  }
  hipMemset(pointer, 0, bytes);
  return pointer;
}

void freeHip(void* pointer) {
  if (pointer != nullptr) {
    hipFree(pointer);
  }
}

bool launchHip(void* entry, GpuArguments& args, std::size_t count, void* stream) {
  const unsigned blocks = blocksFor(count);
  if (blocks == 0 || entry == nullptr) {
    return blocks == 0;
  }
  auto* function = static_cast<hipFunction_t>(entry);
  const hipError_t result = hipModuleLaunchKernel(function,
                                                  blocks,
                                                  1,
                                                  1,
                                                  DefaultBlockSize,
                                                  1,
                                                  1,
                                                  0,
                                                  static_cast<hipStream_t>(stream),
                                                  args.data(),
                                                  nullptr);
  if (result != hipSuccess) {
    int bytes = 0;
    static_cast<void>(hipFuncGetAttribute(&bytes, HIP_FUNC_ATTRIBUTE_LOCAL_SIZE_BYTES, function));
    logLaunchFailure(hipGetErrorName(result), bytes);
  }
  return result == hipSuccess;
}

bool copyToHip(void* target, const void* source, std::size_t bytes) {
  return hipMemcpy(target, source, bytes, hipMemcpyHostToDevice) == hipSuccess;
}

bool copyFromHip(void* target, const void* source, std::size_t bytes) {
  return hipMemcpy(target, source, bytes, hipMemcpyDeviceToHost) == hipSuccess;
}

bool synchronizeHip() { return hipDeviceSynchronize() == hipSuccess; }

bool recordedHip(void* stream) {
  hipStreamCaptureStatus status = hipStreamCaptureStatusNone;
  return hipStreamIsCapturing(static_cast<hipStream_t>(stream), &status) == hipSuccess &&
         status != hipStreamCaptureStatusNone;
}

bool deviceAccessibleHip(const void* pointer) {
  hipPointerAttribute_t attributes{};
  if (hipPointerGetAttributes(&attributes, pointer) != hipSuccess) {
    return false;
  }
  return attributes.type == hipMemoryTypeDevice || attributes.type == hipMemoryTypeUnified;
}

#endif // SEISSOL_EXPR_HAVE_HIPRTC

#if defined(SEISSOL_EXPR_HAVE_SYCL)

namespace syclex = sycl::ext::oneapi::experimental;

using OpenClExecutable = sycl::kernel_bundle<sycl::bundle_state::executable>;

/// `source` built on the context of `queue`; none, with the diagnostics of the compiler in
/// `failure`, where it does not build.
std::optional<OpenClExecutable>
    buildOpenCl(sycl::queue& queue, const std::string& source, bool strict, std::string& failure) {
  // the log of the compiler, which the exception of a failed build does not carry
  std::string log;
  try {
    // without contraction by the compiler, as on CUDA; as written, division and square root in
    // binary32 correctly rounded as well, which OpenCL leaves to an option of the build
    auto bundle =
        syclex::create_kernel_bundle_from_source(queue.get_context(),
                                                 syclex::source_language::opencl,
                                                 "#pragma OPENCL FP_CONTRACT OFF\n" + source);
    const std::vector<std::string> options{"-cl-fp32-correctly-rounded-divide-sqrt"};
    return strict ? syclex::build(
                        bundle,
                        syclex::properties{syclex::build_options{options}, syclex::save_log{&log}})
                  : syclex::build(bundle, syclex::properties{syclex::save_log{&log}});
  } catch (const sycl::exception& error) {
    // The diagnostics of the compiler, which for generated source are the only thing that makes a
    // failure actionable.
    failure = log.empty() ? std::string(error.what()) : std::string(error.what()) + "\n" + log;
    return std::nullopt;
  }
}

/// Build the OpenCL C source into a sycl::kernel on `queue`'s context.
///
/// WHY THE SOURCE IS OpenCL C AND THE ENQUEUE IS SYCL. Raw OpenCL would need
/// sycl::get_native<backend::opencl>() on the queue, which fails when the SYCL
/// backend is Level Zero -- the normal case on an Intel GPU. Going through
/// kernel_compiler keeps the enqueue backend-agnostic. Keeping the SOURCE in
/// OpenCL C rather than SYCL keeps the half that would be expensive to change
/// out of an extension whose own specification says shipping software should
/// not depend on it.
///
/// WHAT IS QUERIED AND WHY. Whether a backend accepts OpenCL C source is a
/// property of the BACKEND, not of the build: a Level Zero device may decline
/// it even where the extension is present. So it is asked at run time and a
/// refusal falls back like any other, rather than being assumed at configure
/// time and failing on the machine that matters.
DeviceFunction compileOpenCl(const std::string& source, void* queuePointer, bool strict) {
  DeviceFunction loaded;
  if (queuePointer == nullptr) {
    logWarning() << "expr: the OpenCL backend needs a sycl::queue in "
                    "BackendOptions::deviceQueue; using another backend.";
    return loaded;
  }
  auto* queue = static_cast<sycl::queue*>(queuePointer);

  try {
    if (!queue->get_device().ext_oneapi_can_compile(syclex::source_language::opencl)) {
      logWarning() << "expr: this device does not compile OpenCL C at run time; using another "
                      "backend.";
      return loaded;
    }
    std::string failure;
    auto executable = buildOpenCl(*queue, source, strict, failure);
    if (!executable.has_value()) {
      // the private memory of all lanes of a thread in its scratch space, at the width the compiler
      // chose (OpenClSubGroupSize): once more, at the smallest width of the device
      const auto widths = queue->get_device().get_info<sycl::info::device::sub_group_sizes>();
      if (!widths.empty()) {
        const auto width = *std::min_element(widths.begin(), widths.end());
        std::string again;
        executable = buildOpenCl(*queue,
                                 "#define " + std::string(OpenClSubGroupSize) + " " +
                                     std::to_string(width) + "\n" + source,
                                 strict,
                                 again);
        if (executable.has_value()) {
          logInfo() << "expr: the OpenCL kernel builds with sub-groups of" << width
                    << "lanes; at the width the compiler chose, it did not:" << failure;
        } else {
          failure += "\n(with sub-groups of " + std::to_string(width) + " lanes: " + again + ")";
        }
      }
    }
    if (!executable.has_value()) {
      logWarning() << "expr: the OpenCL kernel did not build:" << failure;
      return DeviceFunction{};
    }
    if (!executable->ext_oneapi_has_kernel("seissol_expr_run")) {
      logWarning() << "expr: the generated OpenCL module has no seissol_expr_run.";
      return loaded;
    }
    loaded.module = new OpenClExecutable(*executable);
    loaded.function = new sycl::kernel(executable->ext_oneapi_get_kernel("seissol_expr_run"));
    if (executable->ext_oneapi_has_kernel("seissol_expr_precompute")) {
      loaded.precompute =
          new sycl::kernel(executable->ext_oneapi_get_kernel("seissol_expr_precompute"));
    }
  } catch (const sycl::exception& error) {
    logWarning() << "expr: the OpenCL kernel did not build:" << error.what();
    return DeviceFunction{};
  }
  return loaded;
}

bool launchOpenCl(void* entry, GpuArguments& args, std::size_t count, void* queuePointer) {
  if (entry == nullptr || queuePointer == nullptr) {
    return false;
  }
  if (count == 0) {
    return true;
  }
  auto* queue = static_cast<sycl::queue*>(queuePointer);
  auto* kernel = static_cast<sycl::kernel*>(entry);

  const std::size_t local = DefaultBlockSize;
  const std::size_t groups = blocksFor(count);
  const std::size_t global = groups * local;

  try {
    queue->submit([&](sycl::handler& handler) {
      // raw_kernel_arg, because the kernel's arity is a property of the PROGRAM
      // and there is no compile-time type list to hand to set_args. This is the
      // flat view of the same packing cuLaunchKernel gets as one struct.
      for (std::size_t i = 0; i < args.fieldCount(); ++i) {
        handler.set_arg(static_cast<int>(i),
                        syclex::raw_kernel_arg(args.fieldData(i), args.fieldSize(i)));
      }
      handler.parallel_for(sycl::nd_range<1>{sycl::range<1>{global}, sycl::range<1>{local}},
                           *kernel);
    });
  } catch (const sycl::exception& error) {
    logError() << "expr: launching the OpenCL kernel failed:" << error.what();
    return false;
  }
  return true;
}

void* allocOpenCl(std::size_t bytes, void* queuePointer) {
  if (bytes == 0 || queuePointer == nullptr) {
    return nullptr;
  }
  auto* queue = static_cast<sycl::queue*>(queuePointer);
  void* pointer = sycl::malloc_device(bytes, *queue);
  if (pointer != nullptr) {
    queue->memset(pointer, 0, bytes).wait();
  }
  return pointer;
}

void freeOpenCl(void* pointer, void* queuePointer) {
  if (pointer != nullptr && queuePointer != nullptr) {
    sycl::free(pointer, *static_cast<sycl::queue*>(queuePointer));
  }
}

bool copyOpenCl(void* target, const void* source, std::size_t bytes, void* queuePointer) {
  if (queuePointer == nullptr) {
    return false;
  }
  try {
    static_cast<sycl::queue*>(queuePointer)->memcpy(target, source, bytes).wait();
  } catch (const sycl::exception& error) {
    logWarning() << "expr: a copy to or from the device failed:" << error.what();
    return false;
  }
  return true;
}

bool deviceAccessibleOpenCl(const void* pointer, void* queuePointer) {
  const auto& queue = *static_cast<sycl::queue*>(queuePointer);
  return sycl::get_pointer_type(pointer, queue.get_context()) != sycl::usm::alloc::unknown ||
         queue.get_device().has(sycl::aspect::usm_system_allocations);
}

bool synchronizeOpenCl(void* queuePointer) {
  if (queuePointer == nullptr) {
    return false;
  }
  try {
    static_cast<sycl::queue*>(queuePointer)->wait();
  } catch (const sycl::exception& error) {
    logWarning() << "expr: waiting for the device failed:" << error.what();
    return false;
  }
  return true;
}

bool recordedOpenCl([[maybe_unused]] void* queuePointer) {
#ifdef SYCL_EXT_ONEAPI_GRAPH
  return queuePointer != nullptr &&
         static_cast<sycl::queue*>(queuePointer)->ext_oneapi_get_state() ==
             syclex::queue_state::recording;
#else
  return false;
#endif
}

#endif // SEISSOL_EXPR_HAVE_SYCL

DeviceFunction compileFor(GpuTarget target,
                          const std::string& source,
                          const std::string& arch,
                          void* queue,
                          const std::string& dumpName,
                          bool strict) {
  codegen::dump(dumpName + (target == GpuTarget::OpenCl ? ".cl" : ".cu"), source);
#if defined(SEISSOL_EXPR_HAVE_NVRTC)
  if (target == GpuTarget::Cuda) {
    return compileCuda(source, arch, dumpName);
  }
#endif
#if defined(SEISSOL_EXPR_HAVE_HIPRTC)
  if (target == GpuTarget::Hip) {
    return compileHip(source, arch);
  }
#endif
#if defined(SEISSOL_EXPR_HAVE_SYCL)
  if (target == GpuTarget::OpenCl) {
    return compileOpenCl(source, queue, strict);
  }
#endif
  static_cast<void>(target);
  static_cast<void>(source);
  static_cast<void>(arch);
  static_cast<void>(queue);
  static_cast<void>(dumpName);
  static_cast<void>(strict);
  return {};
}

bool launchFor(GpuTarget target, void* entry, GpuArguments& args, std::size_t count, void* stream) {
#if defined(SEISSOL_EXPR_HAVE_SYCL)
  if (target == GpuTarget::OpenCl) {
    return launchOpenCl(entry, args, count, stream);
  }
#endif
#if defined(SEISSOL_EXPR_HAVE_NVRTC)
  if (target == GpuTarget::Cuda) {
    return launchCuda(entry, args, count, stream);
  }
#endif
#if defined(SEISSOL_EXPR_HAVE_HIPRTC)
  if (target == GpuTarget::Hip) {
    return launchHip(entry, args, count, stream);
  }
#endif
  static_cast<void>(target);
  static_cast<void>(entry);
  static_cast<void>(args);
  static_cast<void>(count);
  static_cast<void>(stream);
  return false;
}

void* allocFor(GpuTarget target, std::size_t bytes, void* queue) {
#if defined(SEISSOL_EXPR_HAVE_SYCL)
  if (target == GpuTarget::OpenCl) {
    return allocOpenCl(bytes, queue);
  }
#endif
  static_cast<void>(queue);
#if defined(SEISSOL_EXPR_HAVE_NVRTC)
  if (target == GpuTarget::Cuda) {
    return allocCuda(bytes);
  }
#endif
#if defined(SEISSOL_EXPR_HAVE_HIPRTC)
  if (target == GpuTarget::Hip) {
    return allocHip(bytes);
  }
#endif
  static_cast<void>(target);
  static_cast<void>(bytes);
  return nullptr;
}

void freeFor(GpuTarget target, void* pointer, void* queue) {
#if defined(SEISSOL_EXPR_HAVE_SYCL)
  if (target == GpuTarget::OpenCl) {
    freeOpenCl(pointer, queue);
    return;
  }
#endif
  static_cast<void>(queue);
#if defined(SEISSOL_EXPR_HAVE_NVRTC)
  if (target == GpuTarget::Cuda) {
    freeCuda(pointer);
    return;
  }
#endif
#if defined(SEISSOL_EXPR_HAVE_HIPRTC)
  if (target == GpuTarget::Hip) {
    freeHip(pointer);
    return;
  }
#endif
  static_cast<void>(target);
  static_cast<void>(pointer);
}

/// A copy of `bytes` from the host to the device; done when it returns.
bool copyToDeviceFor(
    GpuTarget target, void* device, const void* host, std::size_t bytes, void* queue) {
#if defined(SEISSOL_EXPR_HAVE_SYCL)
  if (target == GpuTarget::OpenCl) {
    return copyOpenCl(device, host, bytes, queue);
  }
#endif
  static_cast<void>(queue);
#if defined(SEISSOL_EXPR_HAVE_NVRTC)
  if (target == GpuTarget::Cuda) {
    return copyToCuda(device, host, bytes);
  }
#endif
#if defined(SEISSOL_EXPR_HAVE_HIPRTC)
  if (target == GpuTarget::Hip) {
    return copyToHip(device, host, bytes);
  }
#endif
  static_cast<void>(target);
  static_cast<void>(device);
  static_cast<void>(host);
  static_cast<void>(bytes);
  return false;
}

/// A copy of `bytes` from the device to the host; done when it returns.
bool copyFromDeviceFor(
    GpuTarget target, void* host, const void* device, std::size_t bytes, void* queue) {
#if defined(SEISSOL_EXPR_HAVE_SYCL)
  if (target == GpuTarget::OpenCl) {
    return copyOpenCl(host, device, bytes, queue);
  }
#endif
  static_cast<void>(queue);
#if defined(SEISSOL_EXPR_HAVE_NVRTC)
  if (target == GpuTarget::Cuda) {
    return copyFromCuda(host, device, bytes);
  }
#endif
#if defined(SEISSOL_EXPR_HAVE_HIPRTC)
  if (target == GpuTarget::Hip) {
    return copyFromHip(host, device, bytes);
  }
#endif
  static_cast<void>(target);
  static_cast<void>(device);
  static_cast<void>(host);
  static_cast<void>(bytes);
  return false;
}

/// The work done that was submitted before: on the whole device for CUDA and HIP, on `queues` for
/// OpenCL, whose kernels each run on the queue they were built for.
bool synchronizeFor(GpuTarget target, const std::vector<void*>& queues) {
#if defined(SEISSOL_EXPR_HAVE_SYCL)
  if (target == GpuTarget::OpenCl) {
    bool done = true;
    for (void* queue : queues) {
      done = synchronizeOpenCl(queue) && done;
    }
    return done;
  }
#endif
  static_cast<void>(queues);
#if defined(SEISSOL_EXPR_HAVE_NVRTC)
  if (target == GpuTarget::Cuda) {
    return synchronizeCuda();
  }
#endif
#if defined(SEISSOL_EXPR_HAVE_HIPRTC)
  if (target == GpuTarget::Hip) {
    return synchronizeHip();
  }
#endif
  static_cast<void>(target);
  return false;
}

/// Whether the work given to `stream` is recorded into a graph: it runs when that is launched, so
/// nothing can wait for it, or read what it writes, before.
bool recordedFor(GpuTarget target, void* stream) {
#if defined(SEISSOL_EXPR_HAVE_SYCL)
  if (target == GpuTarget::OpenCl) {
    return recordedOpenCl(stream);
  }
#endif
#if defined(SEISSOL_EXPR_HAVE_NVRTC)
  if (target == GpuTarget::Cuda) {
    return recordedCuda(stream);
  }
#endif
#if defined(SEISSOL_EXPR_HAVE_HIPRTC)
  if (target == GpuTarget::Hip) {
    return recordedHip(stream);
  }
#endif
  static_cast<void>(target);
  static_cast<void>(stream);
  return false;
}

/// Whether the device reaches what a pointer points to, as the driver of `target` knows; that of
/// OpenCL knows it for the context of `queue`. None where there is no driver to ask.
std::function<bool(const void*)> accessibilityCheck(GpuTarget target, void* queue) {
#if defined(SEISSOL_EXPR_HAVE_SYCL)
  if (target == GpuTarget::OpenCl && queue != nullptr) {
    return [queue](const void* pointer) { return deviceAccessibleOpenCl(pointer, queue); };
  }
#endif
#if defined(SEISSOL_EXPR_HAVE_NVRTC)
  if (target == GpuTarget::Cuda) {
    return deviceAccessibleCuda;
  }
#endif
#if defined(SEISSOL_EXPR_HAVE_HIPRTC)
  if (target == GpuTarget::Hip) {
    return deviceAccessibleHip;
  }
#endif
  static_cast<void>(target);
  static_cast<void>(queue);
  return nullptr;
}

// --- what a device found -----------------------------------------------------

/// The kernels and the copies of grids on the device that may find something a run has to end with,
/// each with what reports it, in the order they were made (reportDeviceFailures()).
class DeviceReports {
  public:
  /// Never destroyed: the store of the grids may live until the process ends, and its copies with
  /// it, which take themselves out.
  static DeviceReports& instance() {
    static auto* const reports = new DeviceReports;
    return *reports;
  }

  void add(const void* who, std::function<void()> report) {
    const std::lock_guard<std::mutex> lock(mutex_);
    reports_.emplace_back(who, std::move(report));
  }

  void remove(const void* who) {
    const std::lock_guard<std::mutex> lock(mutex_);
    std::erase_if(reports_, [&](const auto& entry) { return entry.first == who; });
  }

  void report() {
    const std::lock_guard<std::mutex> lock(mutex_);
    for (const auto& [who, report] : reports_) {
      report();
    }
  }

  private:
  std::mutex mutex_;
  std::vector<std::pair<const void*, std::function<void()>>> reports_;
};

// --- grids on the device -----------------------------------------------------

/// The copy of a grid on the device that the kernels sample (a GridStore::Mirror, refreshed where
/// the grid changes): its array, and its descriptor (codegen::GridDescriptor) at an address that
/// stays the same, through which a kernel reads the array -- also one recorded in a graph, which
/// then samples the window of a time-dependent grid that is resident when it runs.
///
/// A refresh copies the whole array, after the work on the device is done: the store refreshes
/// at a synchronization point only, where the window of a time-dependent grid has moved.
class DeviceGridMirror final : public df::GridStore::Mirror {
  public:
  /// The kind of copy in the store (GridStore::mirror()), one per target.
  static int keyOf(GpuTarget target) { return 0x45585000 + static_cast<int>(target); }

  DeviceGridMirror(GpuTarget target, void* queue, const df::GridDesc& desc)
      : target_(target), queue_(queue), path_(desc.label()), fails_(desc.failsAnywhere()),
        timeDependent_(desc.timeDependent()) {
    addQueue(queue);
    if (fails_ || timeDependent_) {
      DeviceReports::instance().add(this, [this] { report(); });
    }
  }

  // Frees nothing: the store that owns it may live until the process ends, past the runtime of the
  // device. finish() frees the memory, at the end of the run.
  ~DeviceGridMirror() override { DeviceReports::instance().remove(this); }

  DeviceGridMirror(const DeviceGridMirror&) = delete;
  DeviceGridMirror& operator=(const DeviceGridMirror&) = delete;
  DeviceGridMirror(DeviceGridMirror&&) = delete;
  DeviceGridMirror& operator=(DeviceGridMirror&&) = delete;

  /// The descriptor on the device, or null where the copy failed.
  [[nodiscard]] void* descriptor() const { return valid_ ? descriptor_ : nullptr; }
  /// the bytes on the device: the values, and the knots of the axes of knots
  [[nodiscard]] std::size_t bytes() const { return bytes_ + knotBytes_; }

  /// A queue a kernel that samples the copy runs on, which a refresh waits for (OpenCL).
  void addQueue(void* queue) {
    if (std::find(queues_.begin(), queues_.end(), queue) == queues_.end()) {
      queues_.push_back(queue);
    }
  }

  void refresh(const df::Grid& grid) override {
    if (finished_ || (descriptor_ != nullptr && revision_ == grid.revision())) {
      return;
    }
    const df::ArrayView* view = grid.arrayView();
    if (view == nullptr) {
      logError() << "expr: the grid" << path_ << "on the device no longer keeps an array.";
      return;
    }
    if (descriptor_ != nullptr) {
      // the kernels that read the copy are done with it; and what they found is reported
      synchronizeFor(target_, queues_);
      report();
    }
    valid_ = false;
    const std::size_t bytes = codegen::gridBytes(*view);
    if (bytes != bytes_) {
      freeFor(target_, data_, queue_);
      data_ = allocFor(target_, bytes, queue_);
      bytes_ = data_ != nullptr ? bytes : 0;
    }
    if (bytes > 0 &&
        (data_ == nullptr || !copyToDeviceFor(target_, data_, view->data, bytes, queue_))) {
      logWarning() << "expr: could not copy the" << bytes << "bytes of the grid" << path_
                   << "to the device.";
      return;
    }
    // the knots of the axes of knots and the reciprocals of their spacings, in one copy
    std::vector<double> staged;
    std::array<std::size_t, df::MaxGridDimensions> knotsAt{};
    std::array<std::size_t, df::MaxGridDimensions> spacingsAt{};
    for (unsigned d = 0; d < view->dimensions && d < df::MaxGridDimensions; ++d) {
      if (view->knots[d] == nullptr) {
        continue;
      }
      knotsAt[d] = staged.size();
      staged.insert(staged.end(), view->knots[d], view->knots[d] + view->num[d]);
      spacingsAt[d] = staged.size();
      const std::size_t spacings =
          std::max<std::size_t>(1, view->num[d] > 0 ? view->num[d] - 1 : 0);
      staged.insert(staged.end(), view->inverseSpacings[d], view->inverseSpacings[d] + spacings);
    }
    const std::size_t knotBytes = staged.size() * sizeof(double);
    if (knotBytes != knotBytes_) {
      freeFor(target_, knots_, queue_);
      knots_ = knotBytes > 0 ? allocFor(target_, knotBytes, queue_) : nullptr;
      knotBytes_ = knots_ != nullptr ? knotBytes : 0;
    }
    if (knotBytes > 0 && (knots_ == nullptr ||
                          !copyToDeviceFor(target_, knots_, staged.data(), knotBytes, queue_))) {
      logWarning() << "expr: could not copy the knots of the grid" << path_ << "to the device.";
      return;
    }
    if (descriptor_ == nullptr) {
      descriptor_ = allocFor(target_, sizeof(codegen::GridDescriptor), queue_);
    }
    codegen::GridDescriptor image = codegen::gridDescriptor(*view, data_);
    const auto base = static_cast<std::uint64_t>(reinterpret_cast<std::uintptr_t>(knots_));
    for (unsigned d = 0; d < view->dimensions && d < df::MaxGridDimensions; ++d) {
      const bool knotted = view->knots[d] != nullptr;
      image.knots[d] = knotted ? base + knotsAt[d] * sizeof(double) : 0;
      image.inverseSpacings[d] = knotted ? base + spacingsAt[d] * sizeof(double) : 0;
    }
    if (descriptor_ == nullptr ||
        !copyToDeviceFor(target_, descriptor_, &image, sizeof(image), queue_)) {
      logWarning() << "expr: could not copy the descriptor of the grid" << path_
                   << "to the device.";
      return;
    }
    // done for a kernel on any stream that follows
    synchronizeFor(target_, queues_);
    revision_ = grid.revision();
    valid_ = true;
  }

  void finish(const df::Grid& /*grid*/) override {
    if (finished_) {
      return;
    }
    finished_ = true;
    if (descriptor_ == nullptr) {
      return;
    }
    synchronizeFor(target_, queues_);
    report();
    freeFor(target_, data_, queue_);
    freeFor(target_, knots_, queue_);
    freeFor(target_, descriptor_, queue_);
    data_ = nullptr;
    knots_ = nullptr;
    descriptor_ = nullptr;
    valid_ = false;
  }

  private:
  /// What the checks of the lookups found, which a kernel cannot raise itself: a sample outside the
  /// volume of a grid whose boundary mode fails there (codegen::GridDescriptor::outside), or at a
  /// time the window of a time-dependent grid did not serve (codegen::GridDescriptor::stale). An
  /// error, as on the host.
  void report() const {
    if (!valid_ || (!fails_ && !timeDependent_)) {
      return;
    }
    static_assert(offsetof(codegen::GridDescriptor, stale) ==
                      offsetof(codegen::GridDescriptor, outside) + sizeof(std::uint64_t),
                  "the flags of a descriptor are read in one copy");
    std::array<std::uint64_t, 2> found{};
    const auto* field =
        static_cast<const char*>(descriptor_) + offsetof(codegen::GridDescriptor, outside);
    if (!copyFromDeviceFor(target_, found.data(), field, sizeof(found), queue_)) {
      return;
    }
    if (found[1] != 0) {
      reportFailure(checkMessage(CheckKind::Window, path_), false);
    }
    if (found[0] != 0) {
      reportFailure(checkMessage(CheckKind::Outside, path_), false);
    }
  }

  GpuTarget target_;
  void* queue_;
  std::vector<void*> queues_;
  std::string path_;
  bool fails_;
  bool timeDependent_;
  void* data_{nullptr};
  std::size_t bytes_{0};
  void* knots_{nullptr};
  std::size_t knotBytes_{0};
  void* descriptor_{nullptr};
  std::uint64_t revision_{0};
  bool valid_{false};
  bool finished_{false};
};

/// The descriptors on the device of the grids `program` looks up, by GridId (null for one it does
/// not look up), with the types of their elements in `layout`; copies a grid to the device where
/// none is there yet. False where a grid cannot go there, which warns.
bool deviceGrids(const Program& program,
                 const LoweredProgram& lowered,
                 GpuTarget target,
                 void* queue,
                 df::GridStore& grids,
                 const std::vector<std::size_t>& gridIds,
                 GpuLayout& layout,
                 std::vector<void*>& pointers) {
  const std::size_t count = program.grids().size();
  // the coordinates and the components each grid is sampled with
  std::vector<std::int32_t> dimensions(count, 0);
  std::vector<std::int32_t> components(count, 0);
  for (std::size_t grid = 0; grid < count && grid < lowered.gridUses().size(); ++grid) {
    dimensions[grid] = lowered.gridUses()[grid].dimensions;
    components[grid] = lowered.gridUses()[grid].components;
  }
  layout.grids.assign(count, df::ElementType::Double);
  pointers.assign(count, nullptr);
  for (std::size_t grid = 0; grid < count; ++grid) {
    if (dimensions[grid] == 0) {
      continue;
    }
    const auto& desc = program.grids()[grid];
    const auto reject = [&](const char* why) {
      logWarning() << "expr: this program cannot run on a device because"
                   << describe(GpuRejection::Lookup) << "-- the grid" << desc.path << why
                   << "-- using another backend.";
      return false;
    };
    if (grid >= gridIds.size()) {
      return reject("is not in the store");
    }
    const std::size_t id = gridIds[grid];
    const df::Grid& source = grids.get(id);
    const df::ArrayView* view = source.arrayView();
    if (view == nullptr) {
      return reject("keeps no array");
    }
    if (static_cast<std::int32_t>(view->dimensions) != dimensions[grid] ||
        components[grid] > static_cast<std::int32_t>(view->components) ||
        view->dimensions > df::MaxGridDimensions) {
      return reject("has other dimensions or fewer components than the lookups");
    }
    layout.grids[grid] = view->type;
    auto* mirror =
        dynamic_cast<DeviceGridMirror*>(grids.mirror(id, DeviceGridMirror::keyOf(target)));
    if (mirror == nullptr) {
      mirror = &dynamic_cast<DeviceGridMirror&>(
          grids.attachMirror(id,
                             DeviceGridMirror::keyOf(target),
                             std::make_unique<DeviceGridMirror>(target, queue, desc)));
      mirror->refresh(source);
      if (mirror->descriptor() != nullptr) {
        logInfo() << "expr: the grid" << desc.label() << "is copied to the device ("
                  << mirror->bytes() << "bytes).";
      }
    }
    mirror->addQueue(queue);
    if (mirror->descriptor() == nullptr) {
      return reject("could not be copied to the device");
    }
    pointers[grid] = mirror->descriptor();
  }
  return true;
}

// --- kernel ------------------------------------------------------------------

class RtcGpuKernel final : public Kernel {
  public:
  RtcGpuKernel(const Program& program,
               Binding& binding,
               LoweredProgram lowered,
               DeviceFunction function,
               GpuTarget target,
               std::size_t elementWidth,
               std::vector<void*> grids,
               df::GridStore& store,
               GpuLayout layout,
               const BackendOptions& options)
      : program_(program), binding_(&binding), lowered_(std::move(lowered)), function_(function),
        target_(target), queue_(options.deviceQueue),
        accessible_(accessibilityCheck(target, options.deviceQueue)), grids_(std::move(grids)),
        store_(&store), layout_(std::move(layout)), raise_(options.raise),
        pointValues_(options.pointValues) {
    // The hoisted values, and the states the table does not keep; both zeroed by allocFor, which
    // is all a zero-initialised state needs (gpuRejection refuses the others).
    const auto stateSlots = static_cast<std::size_t>(lowered_.stateSlotCount());
    const auto hoisted = static_cast<std::size_t>(lowered_.persistentSlotCount()) - stateSlots;
    persistent_ = allocate(hoisted * binding.numPoints() * elementWidth, "hoisted values");
    bool ownsState = false;
    for (std::size_t i = 0; i < binding.states().size(); ++i) {
      ownsState |= !binding.stateKept(i);
    }
    if (ownsState) {
      ownState_ = allocate(stateSlots * binding.numPoints() * elementWidth, "states");
    }
    if (layout_.failure) {
      failure_ = allocate(gpuFailureBytes(layout_), "record of a check");
      DeviceReports::instance().add(this, [this] { reportFailures(); });
    }
  }

  ~RtcGpuKernel() override {
    if (failure_ != nullptr) {
      DeviceReports::instance().remove(this);
    }
    freeFor(target_, persistent_, queue_);
    freeFor(target_, ownState_, queue_);
    freeFor(target_, failure_, queue_);
    for (const auto& [image, device] : images_) {
      freeFor(target_, device, queue_);
    }
  }

  RtcGpuKernel(const RtcGpuKernel&) = delete;
  RtcGpuKernel& operator=(const RtcGpuKernel&) = delete;
  RtcGpuKernel(RtcGpuKernel&&) = delete;
  RtcGpuKernel& operator=(RtcGpuKernel&&) = delete;

  /// Fill the hoisted slots. Safe to call again, and MEANT to be: anything that
  /// changes an input LowerOptions declared invariant -- a velocity model
  /// swapped mid-run by the instantaneous time mirroring, say -- makes the
  /// hoisted values stale, and re-running this is the whole remedy. The buffer
  /// is not reallocated, so the call costs one launch and nothing else.
  void precompute(const DataTable& /*table*/) override {
    if (function_.precompute == nullptr) {
      return;
    }
    KernelArgs args{};
    args.first = 0;
    args.count = binding_->numPoints();
    if (!launch(function_.precompute, args)) {
      logError() << "expr: launching the device precompute stage failed.";
    }
    precomputed_ = true;
  }

  void run(const DataTable& /*table*/) override {
    // The bound bases are used as they are, which is the whole table. There is
    // no table-specific path on a device: the accessors it would need are
    // std::functions.
    KernelArgs args{};
    args.first = 0;
    args.count = binding_->numPoints();
    run(args);
  }

  void run(const KernelArgs& args) override {
    if (function_.precompute != nullptr && !precomputed_) {
      // Same guard as everywhere else: the hoisted slots would read as the
      // zeros the allocation left, which is a plausible wrong answer rather
      // than a fault.
      logError() << "expr: the kernel has a precompute stage that was never run; call "
                    "Kernel::precompute() from prepare().";
    }
    if (!launch(function_.function, args)) {
      logError() << "expr: launching the compiled device kernel failed.";
    }
    if (args.stream == nullptr && failure_ != nullptr) {
      // no stream that somebody waits for, and then asks what the call found
      synchronize(args);
      reportFailures();
    }
    // not a call that is recorded into a graph: it runs when that is launched
    if (!checked_ && !recordedFor(target_, streamFor(args))) {
      checked_ = true;
      check(args);
    } else if (!checked_ && !recorded_ && backendChecks()) {
      recorded_ = true;
      logInfo() << "expr: the first call of the" << name(kind()) << "kernel of program"
                << fingerprintText(program_).c_str()
                << "is recorded into a graph; the kernel is compared with the interpreter at its"
                << "first call outside of one.";
    }
  }

  void reportFailures() override {
    if (failure_ == nullptr) {
      return;
    }
    const std::lock_guard<std::mutex> lock(failureMutex_);
    const auto copied = [](bool done) {
      if (!done) {
        logError() << "expr: what a check found on the device could not be read.";
      }
    };
    std::uint32_t failed = 0;
    copied(copyFromDeviceFor(target_, &failed, failure_, sizeof(failed), queue_));
    if (failed == 0) {
      return;
    }
    // the call that found it may be one of another thread, which still writes the record
    synchronizeFor(target_, queues_);
    std::vector<unsigned char> record(gpuFailureBytes(layout_));
    copied(copyFromDeviceFor(target_, record.data(), failure_, record.size(), queue_));
    const auto failure = gpuFailureOf(record);
    // for the next one, where the caller goes on
    std::fill(record.begin(), record.end(), static_cast<unsigned char>(0));
    copied(copyToDeviceFor(target_, failure_, record.data(), record.size(), queue_));
    if (failure.has_value()) {
      reportFailure(failedCheckMessage(
                        program_, failure->check, failure->point, failure->inputs, pointValues_),
                    raise_);
    }
  }

  [[nodiscard]] BackendKind kind() const override {
    switch (target_) {
    case GpuTarget::Cuda:
      return BackendKind::RtcCuda;
    case GpuTarget::Hip:
      return BackendKind::RtcHip;
    case GpuTarget::OpenCl:
      return BackendKind::RtcOpenCl;
    }
    return BackendKind::RtcCuda;
  }

  private:
  /// The check of the first call (Backend.h, compareValues()) that is not recorded into a graph:
  /// the inputs and outputs of a sample of its points, read back from the device, against the
  /// perturbed reference of the interpreter. A program with state or contractions is not compared,
  /// nor one whose columns cannot be read back.
  void check(const KernelArgs& args) {
    if (!backendChecks() || !program_.state().empty() || !program_.matrices().empty() ||
        !program_.blocks().empty() || args.count == 0) {
      return;
    }
    synchronize(args);
    // what a check found, before the interpreter finds it at the points it compares
    reportFailures();
    // the pool: the points of the smallest hash of their identity
    const bool given = args.identity != nullptr;
    const std::function<std::uint64_t(std::size_t)> identity =
        given ? std::function<std::uint64_t(std::size_t)>([&args](std::size_t point) {
          return args.identity(args.identityContext, point);
        })
              : std::function<std::uint64_t(std::size_t)>(
                    [this](std::size_t point) { return binding_->identity(point); });
    CallPool pool = devicePool(args.first, args.count, identity, given || binding_->identified());
    // the groups and the extreme values over all points of the call, from its columns copied back
    // in one piece each, where it is not too large to
    constexpr std::size_t ScanLimit = std::size_t{1} << 22;
    if (args.count <= ScanLimit) {
      const auto movedOf = [](void* const* bases, std::size_t count, std::size_t i) {
        return i < count && bases != nullptr ? static_cast<const void*>(bases[i]) : nullptr;
      };
      bool readable = true;
      std::vector<std::vector<double>> written(binding_->outputs().size());
      for (std::size_t o = 0; o < written.size() && readable; ++o) {
        readable = readColumn(binding_->outputs()[o],
                              movedOf(args.outputs, args.outputCount, o),
                              args.first,
                              args.count,
                              written[o]);
      }
      std::vector<double> groups;
      for (std::size_t i = 0; i < program_.inputs().size() && readable; ++i) {
        if (program_.inputs()[i].name == "group") {
          const void* moved =
              i < args.inputCount && args.inputs != nullptr ? args.inputs[i] : nullptr;
          readable = readColumn(binding_->inputs()[i], moved, args.first, args.count, groups);
        }
      }
      if (readable) {
        scanValues(program_, args.first, args.count, identity, written, groups, pool);
      }
    }
    const std::vector<std::size_t>& points = pool.points;
    const std::size_t inputs = binding_->inputs().size();
    const std::size_t outputs = binding_->outputs().size();
    std::vector<double> inputValues(inputs * points.size());
    std::vector<double> outputValues(outputs * points.size());
    for (std::size_t k = 0; k < points.size(); ++k) {
      for (std::size_t i = 0; i < inputs; ++i) {
        const void* moved =
            i < args.inputCount && args.inputs != nullptr ? args.inputs[i] : nullptr;
        const auto value = readBack(binding_->inputs()[i], moved, points[k]);
        if (!value.has_value()) {
          return;
        }
        inputValues[i * points.size() + k] = *value;
      }
      for (std::size_t o = 0; o < outputs; ++o) {
        const void* moved =
            o < args.outputCount && args.outputs != nullptr ? args.outputs[o] : nullptr;
        const auto value = readBack(binding_->outputs()[o], moved, points[k]);
        if (!value.has_value()) {
          return;
        }
        outputValues[o * points.size() + k] = *value;
      }
    }
    const auto comparison = compareValues(program_,
                                          *store_,
                                          pool,
                                          inputValues,
                                          outputValues,
                                          kind(),
                                          !lowered_.contracted(),
                                          storedTypes(*binding_));
    if (comparison.has_value()) {
      reportComparison(program_, kind(), *comparison);
    }
  }

  /// The work done up to the call `args`.
  void synchronize(const KernelArgs& args) const {
    void* stream = streamFor(args);
    synchronizeFor(target_, {stream != nullptr ? stream : queue_});
  }

  /// `bytes` at `source`, on the device or on the host.
  [[nodiscard]] bool read(void* destination, const void* source, std::size_t bytes) const {
    if (accessible_ != nullptr && accessible_(source)) {
      return copyFromDeviceFor(target_, destination, source, bytes, queue_);
    }
    std::memcpy(destination, source, bytes);
    return true;
  }

  /// The values of `column` at the points [first, first + count), [point - first]: the index of
  /// its cells and the bytes the points reach, copied in one piece each. False where it has no
  /// view, or where the points reach more than 256 MiB.
  [[nodiscard]] bool readColumn(const ColumnBinding& column,
                                const void* moved,
                                std::size_t first,
                                std::size_t count,
                                std::vector<double>& out) const {
    constexpr std::size_t MaxBytes = std::size_t{1} << 28;
    if (!column.view.has_value() || count == 0) {
      return false;
    }
    const auto& view = *column.view;
    const std::size_t firstElement = first / view.divisor;
    const std::size_t elementCount = (first + count - 1) / view.divisor - firstElement + 1;
    std::vector<std::size_t> elements(elementCount);
    if (view.index != nullptr) {
      std::vector<std::uint32_t> index(elementCount);
      if (!read(index.data(), view.index + firstElement, elementCount * sizeof(std::uint32_t))) {
        return false;
      }
      std::copy(index.begin(), index.end(), elements.begin());
    } else {
      for (std::size_t e = 0; e < elementCount; ++e) {
        elements[e] = firstElement + e;
      }
    }
    std::size_t width = 0;
    switch (column.tableType) {
    case reader::scripting::DataType::F32:
    case reader::scripting::DataType::I32:
      width = 4;
      break;
    case reader::scripting::DataType::F64:
    case reader::scripting::DataType::I64:
      width = 8;
      break;
    }
    const auto [lowest, highest] = std::minmax_element(elements.begin(), elements.end());
    const std::size_t from = view.byteOffset + *lowest * view.byteStride;
    const std::size_t to = view.byteOffset + *highest * view.byteStride +
                           (view.divisor - 1) * view.pointStride + width;
    if (to - from > MaxBytes) {
      return false;
    }
    std::vector<char> bytes(to - from);
    const char* base = static_cast<const char*>(moved != nullptr ? moved : view.base);
    if (!read(bytes.data(), base + from, bytes.size())) {
      return false;
    }
    out.resize(count);
    for (std::size_t k = 0; k < count; ++k) {
      const std::size_t point = first + k;
      const std::size_t element = elements[point / view.divisor - firstElement];
      const char* at = bytes.data() + view.byteOffset + element * view.byteStride +
                       (point % view.divisor) * view.pointStride - from;
      const auto fetch = [&](auto value) {
        std::memcpy(&value, at, sizeof(value));
        return static_cast<double>(value);
      };
      switch (column.tableType) {
      case reader::scripting::DataType::F32:
        out[k] = fetch(0.0F);
        break;
      case reader::scripting::DataType::F64:
        out[k] = fetch(0.0);
        break;
      case reader::scripting::DataType::I32:
        out[k] = fetch(std::int32_t{0});
        break;
      case reader::scripting::DataType::I64:
        out[k] = fetch(std::int64_t{0});
        break;
      }
    }
    return true;
  }

  /// The value of `column` at `point`, through the base of the call (`moved`, where non-null) or
  /// the bound one, its offset and strides, and its index of cells, wherever they lie.
  [[nodiscard]] std::optional<double>
      readBack(const ColumnBinding& column, const void* moved, std::size_t point) const {
    if (!column.view.has_value()) {
      return std::nullopt;
    }
    const auto& view = *column.view;
    std::size_t element = point / view.divisor;
    if (view.index != nullptr) {
      std::uint32_t entry = 0;
      if (!read(&entry, view.index + element, sizeof(entry))) {
        return std::nullopt;
      }
      element = entry;
    }
    const char* base = static_cast<const char*>(moved != nullptr ? moved : view.base);
    const char* address = base + view.byteOffset + element * view.byteStride +
                          (point % view.divisor) * view.pointStride;
    const auto fetch = [&](auto value) -> std::optional<double> {
      if (!read(&value, address, sizeof(value))) {
        return std::nullopt;
      }
      return static_cast<double>(value);
    };
    switch (column.tableType) {
    case reader::scripting::DataType::F32:
      return fetch(0.0F);
    case reader::scripting::DataType::F64:
      return fetch(0.0);
    case reader::scripting::DataType::I32:
      return fetch(std::int32_t{0});
    case reader::scripting::DataType::I64:
      return fetch(std::int64_t{0});
    }
    return std::nullopt;
  }

  [[nodiscard]] void* allocate(std::size_t bytes, const char* what) const {
    if (bytes == 0) {
      return nullptr;
    }
    void* pointer = allocFor(target_, bytes, queue_);
    if (pointer == nullptr) {
      logError() << "expr: could not allocate" << bytes << "bytes of device memory for the" << what
                 << ".";
    }
    return pointer;
  }

  /// The per-call stream wins, which is what lets a caller overlap two evaluations -- and what
  /// orders an evaluation after the work it reads on that stream (the derived outputs after the
  /// correction of their cluster). The OpenCL kernel bundle belongs to the context of the queue it
  /// was BUILT against, so a per-call queue of another context falls back to that queue, which
  /// then orders nothing: the queues of SeisSol share the default context of their device.
  [[nodiscard]] void* streamFor(const KernelArgs& args) const {
#if defined(SEISSOL_EXPR_HAVE_SYCL)
    if (target_ == GpuTarget::OpenCl) {
      if (args.stream == nullptr || queue_ == nullptr) {
        return queue_;
      }
      if (static_cast<sycl::queue*>(args.stream)->get_context() !=
          static_cast<sycl::queue*>(queue_)->get_context()) {
        static bool warned = false;
        if (!warned) {
          warned = true;
          logWarning() << "expr: a queue of another SYCL context than the one the OpenCL kernel "
                          "was built in; enqueuing on that one instead.";
        }
        return queue_;
      }
      return args.stream;
    }
#endif
    return args.stream;
  }

  /// Launches `entry` for the call `args`: with its arguments by value, or through device memory
  /// (GpuLayout::indirect) -- the image of the fields that stay from call to call, copied there
  /// once per distinct image (its bases change with the layer, not with the call), and the fields
  /// that change by value.
  bool launch(void* entry, const KernelArgs& args) {
    GpuArguments packed(*binding_, args, persistent_, ownState_, grids_, failure_);
    if (failure_ != nullptr && target_ == GpuTarget::OpenCl) {
      const std::lock_guard<std::mutex> lock(failureMutex_);
      if (std::find(queues_.begin(), queues_.end(), streamFor(args)) == queues_.end()) {
        queues_.push_back(streamFor(args));
      }
    }
    if (!layout_.indirect) {
      return launchFor(target_, entry, packed, args.count, streamFor(args));
    }
    const void* image = deviceImage(packed.staticImage());
    if (image == nullptr) {
      return false;
    }
    GpuArguments indirect(GpuArguments::Indirect{}, image, packed.dynamicImage());
    return launchFor(target_, entry, indirect, args.count, streamFor(args));
  }

  /// The device copy of a static argument image, made the first time the image is seen. The copy
  /// waits for it, so the image is complete before any launch reads it; and the image is never
  /// rewritten, so no launch in flight sees it change.
  const void* deviceImage(const std::vector<unsigned char>& image) {
    const std::lock_guard<std::mutex> lock(imagesMutex_);
    const auto found = images_.find(image);
    if (found != images_.end()) {
      return found->second;
    }
    void* device = allocFor(target_, image.size(), queue_);
    if (device == nullptr ||
        !copyToDeviceFor(target_, device, image.data(), image.size(), queue_)) {
      freeFor(target_, device, queue_);
      logWarning() << "expr: the arguments of a device kernel could not be copied to the device.";
      return nullptr;
    }
    if (images_.size() == 4096) {
      // the bases of a call change from call to call, not from layer to layer: every call then
      // copies its arguments once more, and keeps the copy
      logWarning()
          << "expr: a device kernel got 4096 distinct argument images; their device copies "
             "are kept until the kernel goes.";
    }
    images_.emplace(image, device);
    return device;
  }

  Program program_;
  Binding* binding_;
  LoweredProgram lowered_;
  DeviceFunction function_;
  GpuTarget target_;
  void* queue_{nullptr};
  /// whether the device reaches a pointer, i.e. the driver has to copy what it points to
  std::function<bool(const void*)> accessible_;
  /// the descriptors of the grids it samples, on the device (deviceGrids())
  std::vector<void*> grids_;
  df::GridStore* store_;
  void* persistent_{nullptr};
  void* ownState_{nullptr};
  GpuLayout layout_;
  /// the record of a point that does not meet a check (gpuFailureBytes()), of a program with
  /// checks; and for OpenCL the queues of its calls, which synchronizeFor() waits for
  void* failure_{nullptr};
  std::vector<void*> queues_;
  std::mutex failureMutex_;
  bool raise_{false};
  PointValues pointValues_;
  bool precomputed_{false};
  bool checked_{false};
  /// whether a call before the check was recorded into a graph
  bool recorded_{false};
  /// with the arguments through device memory (GpuLayout::indirect), the device copies of their
  /// static images
  std::mutex imagesMutex_;
  std::map<std::vector<unsigned char>, void*> images_;
};

} // namespace

bool gpuRuntimeAvailable(GpuTarget target) {
#if defined(SEISSOL_EXPR_HAVE_SYCL)
  if (target == GpuTarget::OpenCl) {
    return true;
  }
#endif
#if defined(SEISSOL_EXPR_HAVE_NVRTC)
  if (target == GpuTarget::Cuda) {
    return true;
  }
#endif
#if defined(SEISSOL_EXPR_HAVE_HIPRTC)
  if (target == GpuTarget::Hip) {
    return true;
  }
#endif
  static_cast<void>(target);
  return false;
}

bool deviceRuntimeAvailable() {
  switch (deviceBackendOfBuild()) {
  case BackendKind::RtcCuda:
    return gpuRuntimeAvailable(GpuTarget::Cuda);
  case BackendKind::RtcHip:
    return gpuRuntimeAvailable(GpuTarget::Hip);
  case BackendKind::RtcOpenCl:
    return gpuRuntimeAvailable(GpuTarget::OpenCl);
  default:
    return false;
  }
}

void reportDeviceFailures() { DeviceReports::instance().report(); }

std::size_t rtcGpuCacheSize() {
  const std::lock_guard<std::mutex> lock(cacheMutex());
  return cache().size();
}

std::unique_ptr<Kernel> makeRtcGpuKernel(const Program& program,
                                         Binding& binding,
                                         LoweredProgram lowered,
                                         const BackendOptions& options,
                                         GpuTarget target,
                                         df::GridStore& grids,
                                         const std::vector<std::size_t>& gridIds) {
  if (!gpuRuntimeAvailable(target)) {
    logWarning() << "expr: this build has no runtime compiler for the requested device backend.";
    return nullptr;
  }

  const GpuRejection rejection =
      gpuRejection(program, lowered, binding, accessibilityCheck(target, options.deviceQueue));
  if (rejection != GpuRejection::None) {
    logWarning() << "expr: this program cannot run on a device because" << describe(rejection)
                 << "-- using another backend.";
    return nullptr;
  }

  GpuLayout layout = gpuLayoutOf(binding);
  // the grids it samples, on the device
  std::vector<void*> gridPointers;
  if (lowered.usesGrids() &&
      !deviceGrids(
          program, lowered, target, options.deviceQueue, grids, gridIds, layout, gridPointers)) {
    return nullptr;
  }
  // PTX for compute_75 runs on every later device, by JIT; a HIP code object has to be for the
  // device itself, which HIPRTC compiles for when it is given none.
  std::string arch = options.arch;
  if (arch.empty() && target == GpuTarget::Cuda) {
    arch = "75";
  }
  // as written where the kernel or the run asks for it
  const bool strict = options.strict || scriptSettings().strict;
  // where a point that does not meet a check of the program is recorded
  layout.failure = !program.checks().empty();
  // arguments beyond what the target takes by value go through device memory
  layout.indirect = gpuArgumentBytes(layout) > gpuArgumentLimit(target);
  const CacheKey key{program.fingerprint(),
                     options.lowering.fingerprint(),
                     layout.fingerprint(),
                     target,
                     program.computeType(),
                     arch,
                     strict};

  DeviceFunction function;
  {
    // Held across the compile. This runs from prepare(), where serialising a
    // handful of compiles costs nothing and two threads building the same
    // kernel would be pure waste.
    const std::lock_guard<std::mutex> lock(cacheMutex());
    auto found = cache().find(key);
    if (found == cache().end()) {
      const std::string source = emitGpuSource(program, lowered, layout, target);
      std::ostringstream dumpName;
      dumpName << "expr-" << std::hex << program.fingerprint() << std::dec << "-"
               << (program.computeType() == ComputeType::F32 ? "f32" : "f64") << "-" << arch
               << (strict ? "-strict" : "");
      found = cache()
                  .emplace(
                      key,
                      compileFor(target, source, arch, options.deviceQueue, dumpName.str(), strict))
                  .first;
    }
    function = found->second;
  }
  if (!function.valid()) {
    return nullptr;
  }

  if (!options.quiet) {
    logInfo()
        << "expr: compiled device kernel --" << lowered.summary().c_str() << "--"
        << cost(program, lowered, program.computeType()).summary(program.computeType()).c_str()
        << "-- for" << arch << (layout.indirect ? "-- its arguments through device memory" : "");
  }
  // the hoisted values and the states the kernel keeps, in the type the data moves in
  const std::size_t width = lowered.dataType() == ComputeType::F32 ? 4 : 8;
  return std::make_unique<RtcGpuKernel>(program,
                                        binding,
                                        std::move(lowered),
                                        function,
                                        target,
                                        width,
                                        std::move(gridPointers),
                                        grids,
                                        std::move(layout),
                                        options);
}

} // namespace seissol::expr
