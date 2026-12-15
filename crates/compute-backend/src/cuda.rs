//! Genuine NVIDIA CUDA Driver API (`nvcuda.dll` / `libcuda.so.1`) FP64 backend
//! using runtime PTX JIT compilation — requires only the GPU driver (no `nvcc` or `cmake`).

use std::ffi::c_void;
use std::sync::Mutex;
use std::time::Instant;

use linear_algebra::{Matrix64, SymmetricEigen};
use quantum_types::{EngineError, Result};

use crate::dynlib::{DynamicLib, cstr_buf_to_string};
use crate::{BackendKind, ComputeBackend, CpuReferenceBackend, DeviceCapabilities, GpuTelemetry};

type CuResult = i32;
type CuDevice = i32;
type CuContext = *mut c_void;
type CuModule = *mut c_void;
type CuFunction = *mut c_void;
type CuDevicePtr = u64;

const CUDA_SUCCESS: CuResult = 0;
const CU_DEVICE_ATTRIBUTE_MULTIPROCESSOR_COUNT: i32 = 16;
const CU_DEVICE_ATTRIBUTE_COMPUTE_CAPABILITY_MAJOR: i32 = 75;
const CU_DEVICE_ATTRIBUTE_COMPUTE_CAPABILITY_MINOR: i32 = 76;

/// Embedded IEEE-754 FP64 shared-memory 16x16 tiled DGEMM kernel (`C = A * B`, row-major).
/// Compiled natively by the NVIDIA driver's PTX JIT compiler (`cuModuleLoadData`).
const DGEMM_PTX: &[u8] = b"\
.version 7.0
.target sm_60
.address_size 64

.visible .entry dgemm_tiled16_f64(
    .param .u64 param_A,
    .param .u64 param_B,
    .param .u64 param_C,
    .param .u32 param_M,
    .param .u32 param_N,
    .param .u32 param_K
)
{
    .shared .align 8 .b8 smem_a[2048];
    .shared .align 8 .b8 smem_b[2048];

    .reg .pred %p<8>;
    .reg .u32 %r<24>;
    .reg .u64 %rd<18>;
    .reg .f64 %fd<8>;

    ld.param.u64 %rd1, [param_A];
    ld.param.u64 %rd2, [param_B];
    ld.param.u64 %rd3, [param_C];
    cvta.to.global.u64 %rd4, %rd1;
    cvta.to.global.u64 %rd5, %rd2;
    cvta.to.global.u64 %rd6, %rd3;

    ld.param.u32 %r1, [param_M];
    ld.param.u32 %r2, [param_N];
    ld.param.u32 %r3, [param_K];

    mov.u32 %r4, %tid.x;
    mov.u32 %r5, %tid.y;
    mov.u32 %r6, %ctaid.x;
    mov.u32 %r7, %ctaid.y;

    mad.lo.u32 %r8, %r7, 16, %r5;   // row = blockIdx.y * 16 + ty
    mad.lo.u32 %r9, %r6, 16, %r4;   // col = blockIdx.x * 16 + tx

    mov.u32 %r10, smem_a;
    mov.u32 %r11, smem_b;
    mad.lo.u32 %r12, %r5, 16, %r4;
    shl.b32 %r13, %r12, 3;          // byte offset (ty*16 + tx) * 8

    mov.f64 %fd1, 0d0000000000000000;
    mov.u32 %r14, 0;                // tile_k = 0

LOOP_K:
    setp.ge.u32 %p1, %r14, %r3;
    @%p1 bra DONE_K;

    // Load tile A[row, tile_k + tx] -> smem_a[ty, tx]
    add.u32 %r15, %r14, %r4;
    setp.lt.u32 %p2, %r8, %r1;
    setp.lt.u32 %p3, %r15, %r3;
    and.pred %p4, %p2, %p3;
    mov.f64 %fd2, 0d0000000000000000;
    @%p4 mul.wide.u32 %rd7, %r8, %r3;
    @%p4 cvt.u64.u32 %rd16, %r15;
    @%p4 add.u64 %rd7, %rd7, %rd16;
    @%p4 shl.b64 %rd8, %rd7, 3;
    @%p4 add.u64 %rd9, %rd4, %rd8;
    @%p4 ld.global.f64 %fd2, [%rd9];
    add.u32 %r16, %r10, %r13;
    st.shared.f64 [%r16], %fd2;

    // Load tile B[tile_k + ty, col] -> smem_b[ty, tx]
    add.u32 %r17, %r14, %r5;
    setp.lt.u32 %p5, %r17, %r3;
    setp.lt.u32 %p6, %r9, %r2;
    and.pred %p7, %p5, %p6;
    mov.f64 %fd3, 0d0000000000000000;
    @%p7 mul.wide.u32 %rd10, %r17, %r2;
    @%p7 cvt.u64.u32 %rd17, %r9;
    @%p7 add.u64 %rd10, %rd10, %rd17;
    @%p7 shl.b64 %rd11, %rd10, 3;
    @%p7 add.u64 %rd12, %rd5, %rd11;
    @%p7 ld.global.f64 %fd3, [%rd12];
    add.u32 %r18, %r11, %r13;
    st.shared.f64 [%r18], %fd3;

    bar.sync 0;

    // Inner product over k_inner = 0..16
    mov.u32 %r19, 0;
INNER_16:
    mad.lo.u32 %r20, %r5, 16, %r19;
    shl.b32 %r20, %r20, 3;
    add.u32 %r20, %r10, %r20;
    ld.shared.f64 %fd4, [%r20];

    mad.lo.u32 %r21, %r19, 16, %r4;
    shl.b32 %r21, %r21, 3;
    add.u32 %r21, %r11, %r21;
    ld.shared.f64 %fd5, [%r21];

    fma.rn.f64 %fd1, %fd4, %fd5, %fd1;
    add.u32 %r19, %r19, 1;
    setp.lt.u32 %p2, %r19, 16;
    @%p2 bra INNER_16;

    bar.sync 0;
    add.u32 %r14, %r14, 16;
    bra LOOP_K;

DONE_K:
    setp.lt.u32 %p2, %r8, %r1;
    setp.lt.u32 %p3, %r9, %r2;
    and.pred %p4, %p2, %p3;
    @!%p4 bra EXIT;

    mul.wide.u32 %rd13, %r8, %r2;
    cvt.u64.u32 %rd16, %r9;
    add.u64 %rd13, %rd13, %rd16;
    shl.b64 %rd14, %rd13, 3;
    add.u64 %rd15, %rd6, %rd14;
    st.global.f64 [%rd15], %fd1;

EXIT:
    ret;
}

.visible .entry dgemm_at_b_tiled16_f64(
    .param .u64 param_A,
    .param .u64 param_B,
    .param .u64 param_C,
    .param .u32 param_M,
    .param .u32 param_N,
    .param .u32 param_K
)
{
    .shared .align 8 .b8 smem_a[2048];
    .shared .align 8 .b8 smem_b[2048];

    .reg .pred %p<8>;
    .reg .u32 %r<24>;
    .reg .u64 %rd<18>;
    .reg .f64 %fd<8>;

    ld.param.u64 %rd1, [param_A];
    ld.param.u64 %rd2, [param_B];
    ld.param.u64 %rd3, [param_C];
    cvta.to.global.u64 %rd4, %rd1;
    cvta.to.global.u64 %rd5, %rd2;
    cvta.to.global.u64 %rd6, %rd3;

    ld.param.u32 %r1, [param_M];
    ld.param.u32 %r2, [param_N];
    ld.param.u32 %r3, [param_K];

    mov.u32 %r4, %tid.x;
    mov.u32 %r5, %tid.y;
    mov.u32 %r6, %ctaid.x;
    mov.u32 %r7, %ctaid.y;

    mad.lo.u32 %r8, %r7, 16, %r5;   // row in 0..M
    mad.lo.u32 %r9, %r6, 16, %r4;   // col in 0..N

    mov.u32 %r10, smem_a;
    mov.u32 %r11, smem_b;
    mad.lo.u32 %r12, %r5, 16, %r4;
    shl.b32 %r13, %r12, 3;

    mov.f64 %fd1, 0d0000000000000000;
    mov.u32 %r14, 0;

ATB_LOOP_K:
    setp.ge.u32 %p1, %r14, %r3;
    @%p1 bra ATB_DONE_K;

    // Load A[tile_k + tx, row] -> smem_a[ty, tx] (A is K x M)
    add.u32 %r15, %r14, %r4;
    setp.lt.u32 %p2, %r8, %r1;
    setp.lt.u32 %p3, %r15, %r3;
    and.pred %p4, %p2, %p3;
    mov.f64 %fd2, 0d0000000000000000;
    @%p4 mul.wide.u32 %rd7, %r15, %r1;
    @%p4 cvt.u64.u32 %rd16, %r8;
    @%p4 add.u64 %rd7, %rd7, %rd16;
    @%p4 shl.b64 %rd8, %rd7, 3;
    @%p4 add.u64 %rd9, %rd4, %rd8;
    @%p4 ld.global.f64 %fd2, [%rd9];
    add.u32 %r16, %r10, %r13;
    st.shared.f64 [%r16], %fd2;

    // Load B[tile_k + ty, col] -> smem_b[ty, tx] (B is K x N)
    add.u32 %r17, %r14, %r5;
    setp.lt.u32 %p5, %r17, %r3;
    setp.lt.u32 %p6, %r9, %r2;
    and.pred %p7, %p5, %p6;
    mov.f64 %fd3, 0d0000000000000000;
    @%p7 mul.wide.u32 %rd10, %r17, %r2;
    @%p7 cvt.u64.u32 %rd17, %r9;
    @%p7 add.u64 %rd10, %rd10, %rd17;
    @%p7 shl.b64 %rd11, %rd10, 3;
    @%p7 add.u64 %rd12, %rd5, %rd11;
    @%p7 ld.global.f64 %fd3, [%rd12];
    add.u32 %r18, %r11, %r13;
    st.shared.f64 [%r18], %fd3;

    bar.sync 0;

    mov.u32 %r19, 0;
ATB_INNER_16:
    mad.lo.u32 %r20, %r5, 16, %r19;
    shl.b32 %r20, %r20, 3;
    add.u32 %r20, %r10, %r20;
    ld.shared.f64 %fd4, [%r20];

    mad.lo.u32 %r21, %r19, 16, %r4;
    shl.b32 %r21, %r21, 3;
    add.u32 %r21, %r11, %r21;
    ld.shared.f64 %fd5, [%r21];

    fma.rn.f64 %fd1, %fd4, %fd5, %fd1;
    add.u32 %r19, %r19, 1;
    setp.lt.u32 %p2, %r19, 16;
    @%p2 bra ATB_INNER_16;

    bar.sync 0;
    add.u32 %r14, %r14, 16;
    bra ATB_LOOP_K;

ATB_DONE_K:
    setp.lt.u32 %p2, %r8, %r1;
    setp.lt.u32 %p3, %r9, %r2;
    and.pred %p4, %p2, %p3;
    @!%p4 bra ATB_EXIT;

    mul.wide.u32 %rd13, %r8, %r2;
    cvt.u64.u32 %rd16, %r9;
    add.u64 %rd13, %rd13, %rd16;
    shl.b64 %rd14, %rd13, 3;
    add.u64 %rd15, %rd6, %rd14;
    st.global.f64 [%rd15], %fd1;

ATB_EXIT:
    ret;
}

.visible .entry row_dot_f64(
    .param .u64 param_A,
    .param .u64 param_B,
    .param .u64 param_out,
    .param .u32 param_rows,
    .param .u32 param_cols
)
{
    .reg .pred %p<3>;
    .reg .u32 %r<7>;
    .reg .u64 %rd<13>;
    .reg .f64 %fd<4>;

    ld.param.u64 %rd1, [param_A];
    ld.param.u64 %rd2, [param_B];
    ld.param.u64 %rd3, [param_out];
    cvta.to.global.u64 %rd4, %rd1;
    cvta.to.global.u64 %rd5, %rd2;
    cvta.to.global.u64 %rd6, %rd3;

    ld.param.u32 %r1, [param_rows];
    ld.param.u32 %r2, [param_cols];

    mov.u32 %r3, %tid.x;
    mov.u32 %r4, %ctaid.x;
    mov.u32 %r5, %ntid.x;
    mad.lo.u32 %r6, %r4, %r5, %r3; // row index

    setp.ge.u32 %p1, %r6, %r1;
    @%p1 bra RD_EXIT;

    mul.wide.u32 %rd7, %r6, %r2;
    shl.b64 %rd8, %rd7, 3;
    add.u64 %rd9, %rd4, %rd8;
    add.u64 %rd10, %rd5, %rd8;

    mov.f64 %fd1, 0d0000000000000000;
    mov.u32 %r3, 0;
RD_LOOP:
    setp.ge.u32 %p2, %r3, %r2;
    @%p2 bra RD_DONE;

    ld.global.f64 %fd2, [%rd9];
    ld.global.f64 %fd3, [%rd10];
    fma.rn.f64 %fd1, %fd2, %fd3, %fd1;

    add.u64 %rd9, %rd9, 8;
    add.u64 %rd10, %rd10, 8;
    add.u32 %r3, %r3, 1;
    bra RD_LOOP;

RD_DONE:
    cvt.u64.u32 %rd11, %r6;
    shl.b64 %rd11, %rd11, 3;
    add.u64 %rd12, %rd6, %rd11;
    st.global.f64 [%rd12], %fd1;

RD_EXIT:
    ret;
}
\0";

struct CudaApi {
    _lib: DynamicLib,
    cu_init: unsafe extern "system" fn(u32) -> CuResult,
    cu_device_get_count: unsafe extern "system" fn(*mut i32) -> CuResult,
    cu_device_get: unsafe extern "system" fn(*mut CuDevice, i32) -> CuResult,
    cu_device_get_name: unsafe extern "system" fn(*mut u8, i32, CuDevice) -> CuResult,
    cu_device_total_mem: unsafe extern "system" fn(*mut usize, CuDevice) -> CuResult,
    cu_device_get_attribute: unsafe extern "system" fn(*mut i32, i32, CuDevice) -> CuResult,
    cu_ctx_create: unsafe extern "system" fn(*mut CuContext, u32, CuDevice) -> CuResult,
    cu_ctx_destroy: unsafe extern "system" fn(CuContext) -> CuResult,
    cu_ctx_set_current: unsafe extern "system" fn(CuContext) -> CuResult,
    cu_ctx_synchronize: unsafe extern "system" fn() -> CuResult,
    cu_module_load_data: unsafe extern "system" fn(*mut CuModule, *const c_void) -> CuResult,
    cu_module_load_data_ex: unsafe extern "system" fn(
        *mut CuModule,
        *const c_void,
        u32,
        *const i32,
        *const *mut c_void,
    ) -> CuResult,
    cu_module_unload: unsafe extern "system" fn(CuModule) -> CuResult,
    cu_module_get_function:
        unsafe extern "system" fn(*mut CuFunction, CuModule, *const u8) -> CuResult,
    cu_mem_alloc: unsafe extern "system" fn(*mut CuDevicePtr, usize) -> CuResult,
    cu_mem_free: unsafe extern "system" fn(CuDevicePtr) -> CuResult,
    cu_memcpy_htod: unsafe extern "system" fn(CuDevicePtr, *const c_void, usize) -> CuResult,
    cu_memcpy_dtoh: unsafe extern "system" fn(*mut c_void, CuDevicePtr, usize) -> CuResult,
    cu_launch_kernel: unsafe extern "system" fn(
        CuFunction,
        u32,
        u32,
        u32,
        u32,
        u32,
        u32,
        u32,
        *mut c_void,
        *mut *mut c_void,
        *mut *mut c_void,
    ) -> CuResult,
}

impl CudaApi {
    fn load() -> Option<Self> {
        let lib = DynamicLib::open_any(&["nvcuda.dll", "libcuda.so.1", "libcuda.so"])?;
        unsafe {
            let api = Self {
                cu_init: lib.symbol("cuInit")?,
                cu_device_get_count: lib.symbol("cuDeviceGetCount")?,
                cu_device_get: lib.symbol("cuDeviceGet")?,
                cu_device_get_name: lib.symbol("cuDeviceGetName")?,
                cu_device_total_mem: lib.symbol("cuDeviceTotalMem_v2")?,
                cu_device_get_attribute: lib.symbol("cuDeviceGetAttribute")?,
                cu_ctx_create: lib.symbol("cuCtxCreate_v2")?,
                cu_ctx_destroy: lib.symbol("cuCtxDestroy_v2")?,
                cu_ctx_set_current: lib.symbol("cuCtxSetCurrent")?,
                cu_ctx_synchronize: lib.symbol("cuCtxSynchronize")?,
                cu_module_load_data: lib.symbol("cuModuleLoadData")?,
                cu_module_load_data_ex: lib.symbol("cuModuleLoadDataEx")?,
                cu_module_unload: lib.symbol("cuModuleUnload")?,
                cu_module_get_function: lib.symbol("cuModuleGetFunction")?,
                cu_mem_alloc: lib.symbol("cuMemAlloc_v2")?,
                cu_mem_free: lib.symbol("cuMemFree_v2")?,
                cu_memcpy_htod: lib.symbol("cuMemcpyHtoD_v2")?,
                cu_memcpy_dtoh: lib.symbol("cuMemcpyDtoH_v2")?,
                cu_launch_kernel: lib.symbol("cuLaunchKernel")?,
                _lib: lib,
            };
            if (api.cu_init)(0) != CUDA_SUCCESS {
                return None;
            }
            Some(api)
        }
    }
}

/// Discovered CUDA GPU properties.
#[derive(Debug, Clone)]
pub struct CudaDeviceInfo {
    pub ordinal: i32,
    pub name: String,
    pub cc_major: i32,
    pub cc_minor: i32,
    pub sm_count: i32,
    pub vram_bytes: u64,
}

/// Probe available CUDA devices via `nvcuda.dll` / `libcuda.so.1` without creating a context.
#[must_use]
pub fn probe_cuda_devices() -> Vec<CudaDeviceInfo> {
    let Some(api) = CudaApi::load() else {
        return Vec::new();
    };
    let mut count = 0i32;
    if unsafe { (api.cu_device_get_count)(&mut count) } != CUDA_SUCCESS || count <= 0 {
        return Vec::new();
    }
    let mut out = Vec::with_capacity(count as usize);
    for ord in 0..count {
        let mut dev = 0i32;
        if unsafe { (api.cu_device_get)(&mut dev, ord) } != CUDA_SUCCESS {
            continue;
        }
        let mut name_buf = [0u8; 128];
        let _ = unsafe { (api.cu_device_get_name)(name_buf.as_mut_ptr(), 128, dev) };
        let mut vram = 0usize;
        let _ = unsafe { (api.cu_device_total_mem)(&mut vram, dev) };
        let mut cc_maj = 0i32;
        let mut cc_min = 0i32;
        let mut sm = 0i32;
        unsafe {
            let _ = (api.cu_device_get_attribute)(
                &mut cc_maj,
                CU_DEVICE_ATTRIBUTE_COMPUTE_CAPABILITY_MAJOR,
                dev,
            );
            let _ = (api.cu_device_get_attribute)(
                &mut cc_min,
                CU_DEVICE_ATTRIBUTE_COMPUTE_CAPABILITY_MINOR,
                dev,
            );
            let _ = (api.cu_device_get_attribute)(
                &mut sm,
                CU_DEVICE_ATTRIBUTE_MULTIPROCESSOR_COUNT,
                dev,
            );
        }
        out.push(CudaDeviceInfo {
            ordinal: ord,
            name: cstr_buf_to_string(&name_buf),
            cc_major: cc_maj,
            cc_minor: cc_min,
            sm_count: sm,
            vram_bytes: vram as u64,
        });
    }
    out
}

struct CudaScratchState {
    d_a: CuDevicePtr,
    cap_a: usize,
    d_b: CuDevicePtr,
    cap_b: usize,
    d_c: CuDevicePtr,
    cap_c: usize,
    kernel_launches: u64,
    dgemm_calls: u64,
    bytes_htod: u64,
    bytes_dtoh: u64,
    gpu_compute_ms: f64,
}

impl Default for CudaScratchState {
    fn default() -> Self {
        Self {
            d_a: 0,
            cap_a: 0,
            d_b: 0,
            cap_b: 0,
            d_c: 0,
            cap_c: 0,
            kernel_launches: 0,
            dgemm_calls: 0,
            bytes_htod: 0,
            bytes_dtoh: 0,
            gpu_compute_ms: 0.0,
        }
    }
}

/// Live NVIDIA CUDA IEEE-754 FP64 ComputeBackend powered by `nvcuda.dll` + PTX JIT.
///
/// Offloads dense FP64 `matmul`, `matmul_at_b` ($A^T B$), and `row_dot` kernels onto CUDA
/// using persistent device scratch buffers and runtime PTX 7.0 JIT compilation.
pub struct CudaComputeBackend {
    api: CudaApi,
    ctx: CuContext,
    module: CuModule,
    dgemm_fn: CuFunction,
    dgemm_at_b_fn: CuFunction,
    row_dot_fn: CuFunction,
    state: Mutex<CudaScratchState>,
    caps: DeviceCapabilities,
    cpu_fallback: CpuReferenceBackend,
}

unsafe impl Send for CudaComputeBackend {}
unsafe impl Sync for CudaComputeBackend {}

impl CudaComputeBackend {
    /// Initialize CUDA on device `ordinal` (typically `0`) and JIT-compile the FP64 PTX kernels.
    pub fn new(ordinal: i32) -> Result<Self> {
        let api = CudaApi::load().ok_or_else(|| {
            EngineError::UnsupportedFeature(
                "NVIDIA CUDA driver library (nvcuda.dll / libcuda.so.1) is unavailable".into(),
            )
        })?;
        let mut count = 0i32;
        let rc = unsafe { (api.cu_device_get_count)(&mut count) };
        if rc != CUDA_SUCCESS || ordinal >= count {
            return Err(EngineError::UnsupportedFeature(format!(
                "CUDA device {ordinal} not found (detected {count} devices)"
            )));
        }
        let mut dev = 0i32;
        check_cu(
            unsafe { (api.cu_device_get)(&mut dev, ordinal) },
            "cuDeviceGet",
        )?;

        let mut name_buf = [0u8; 128];
        check_cu(
            unsafe { (api.cu_device_get_name)(name_buf.as_mut_ptr(), 128, dev) },
            "cuDeviceGetName",
        )?;
        let mut vram = 0usize;
        check_cu(
            unsafe { (api.cu_device_total_mem)(&mut vram, dev) },
            "cuDeviceTotalMem_v2",
        )?;
        let mut cc_maj = 0i32;
        let mut cc_min = 0i32;
        let mut sm = 0i32;
        unsafe {
            let _ = (api.cu_device_get_attribute)(
                &mut cc_maj,
                CU_DEVICE_ATTRIBUTE_COMPUTE_CAPABILITY_MAJOR,
                dev,
            );
            let _ = (api.cu_device_get_attribute)(
                &mut cc_min,
                CU_DEVICE_ATTRIBUTE_COMPUTE_CAPABILITY_MINOR,
                dev,
            );
            let _ = (api.cu_device_get_attribute)(
                &mut sm,
                CU_DEVICE_ATTRIBUTE_MULTIPROCESSOR_COUNT,
                dev,
            );
        }
        if cc_maj < 6 {
            return Err(EngineError::UnsupportedFeature(format!(
                "CUDA device {} compute capability {cc_maj}.{cc_min} < 6.0 required for FP64 PTX",
                cstr_buf_to_string(&name_buf)
            )));
        }

        let mut ctx: CuContext = std::ptr::null_mut();
        check_cu(
            unsafe { (api.cu_ctx_create)(&mut ctx, 0, dev) },
            "cuCtxCreate_v2",
        )?;

        let _ = &api.cu_module_load_data;
        let mut module: CuModule = std::ptr::null_mut();
        let mut err_buf = vec![0u8; 4096];
        let opts = [
            5i32, /* CU_JIT_ERROR_LOG_BUFFER */
            6i32, /* CU_JIT_ERROR_LOG_BUFFER_SIZE_BYTES */
        ];
        let vals = [
            err_buf.as_mut_ptr().cast::<c_void>(),
            err_buf.len() as *mut c_void,
        ];
        let res_mod = unsafe {
            (api.cu_module_load_data_ex)(
                &mut module,
                DGEMM_PTX.as_ptr().cast(),
                2,
                opts.as_ptr(),
                vals.as_ptr(),
            )
        };
        if res_mod != CUDA_SUCCESS {
            unsafe {
                let _ = (api.cu_ctx_destroy)(ctx);
            }
            let jit_msg = cstr_buf_to_string(&err_buf);
            return Err(EngineError::Numerical(format!(
                "CUDA cuModuleLoadDataEx(PTX) failed ({res_mod}): {jit_msg}"
            )));
        }

        let mut dgemm_fn: CuFunction = std::ptr::null_mut();
        let mut dgemm_at_b_fn: CuFunction = std::ptr::null_mut();
        let mut row_dot_fn: CuFunction = std::ptr::null_mut();
        let rc1 = unsafe {
            (api.cu_module_get_function)(
                &mut dgemm_fn,
                module,
                c"dgemm_tiled16_f64".as_ptr().cast(),
            )
        };
        let rc2 = unsafe {
            (api.cu_module_get_function)(
                &mut dgemm_at_b_fn,
                module,
                c"dgemm_at_b_tiled16_f64".as_ptr().cast(),
            )
        };
        let rc3 = unsafe {
            (api.cu_module_get_function)(&mut row_dot_fn, module, c"row_dot_f64".as_ptr().cast())
        };
        if rc1 != CUDA_SUCCESS || rc2 != CUDA_SUCCESS || rc3 != CUDA_SUCCESS {
            unsafe {
                let _ = (api.cu_module_unload)(module);
                let _ = (api.cu_ctx_destroy)(ctx);
            }
            return Err(EngineError::Numerical(format!(
                "CUDA cuModuleGetFunction failed with codes ({rc1}, {rc2}, {rc3})"
            )));
        }

        let dev_name = format!(
            "{} (sm_{cc_maj}{cc_min}, {sm} SMs)",
            cstr_buf_to_string(&name_buf)
        );
        let cpu_fallback = CpuReferenceBackend::detect();
        let caps = DeviceCapabilities {
            backend: BackendKind::Cuda,
            device_name: dev_name,
            supports_fp64: true,
            logical_threads: cpu_fallback.capabilities().logical_threads,
            vram_bytes: Some(vram as u64),
        };

        Ok(Self {
            api,
            ctx,
            module,
            dgemm_fn,
            dgemm_at_b_fn,
            row_dot_fn,
            state: Mutex::new(CudaScratchState::default()),
            caps,
            cpu_fallback,
        })
    }

    fn ensure_buf(
        &self,
        ptr: &mut CuDevicePtr,
        cap: &mut usize,
        needed: usize,
        label: &str,
    ) -> Result<()> {
        if *cap >= needed && *ptr != 0 {
            return Ok(());
        }
        if *ptr != 0 {
            unsafe {
                let _ = (self.api.cu_mem_free)(*ptr);
            }
            *ptr = 0;
            *cap = 0;
        }
        let alloc_bytes = needed.max(4096);
        check_cu(unsafe { (self.api.cu_mem_alloc)(ptr, alloc_bytes) }, label)?;
        *cap = alloc_bytes;
        Ok(())
    }

    fn launch_dgemm_kernel(
        &self,
        func: CuFunction,
        a: &[f64],
        b: &[f64],
        m: usize,
        k: usize,
        n: usize,
    ) -> Result<Vec<f64>> {
        if m == 0 || k == 0 || n == 0 {
            return Ok(vec![0.0; m * n]);
        }
        let t0 = Instant::now();
        let mut st = self
            .state
            .lock()
            .map_err(|e| EngineError::Numerical(format!("CUDA mutex poisoned: {e}")))?;

        check_cu(
            unsafe { (self.api.cu_ctx_set_current)(self.ctx) },
            "cuCtxSetCurrent",
        )?;

        let bytes_a = std::mem::size_of_val(a);
        let bytes_b = std::mem::size_of_val(b);
        let bytes_c = m * n * std::mem::size_of::<f64>();

        let mut d_a = st.d_a;
        let mut cap_a = st.cap_a;
        let mut d_b = st.d_b;
        let mut cap_b = st.cap_b;
        let mut d_c = st.d_c;
        let mut cap_c = st.cap_c;

        let setup_res = (|| -> Result<()> {
            self.ensure_buf(&mut d_a, &mut cap_a, bytes_a, "cuMemAlloc A")?;
            self.ensure_buf(&mut d_b, &mut cap_b, bytes_b, "cuMemAlloc B")?;
            self.ensure_buf(&mut d_c, &mut cap_c, bytes_c, "cuMemAlloc C")?;
            let t_h2d = quantum_types::stage_timers::timers_enabled().then(Instant::now);
            check_cu(
                unsafe { (self.api.cu_memcpy_htod)(d_a, a.as_ptr().cast(), bytes_a) },
                "cuMemcpyHtoD A",
            )?;
            check_cu(
                unsafe { (self.api.cu_memcpy_htod)(d_b, b.as_ptr().cast(), bytes_b) },
                "cuMemcpyHtoD B",
            )?;
            if let Some(t) = t_h2d {
                quantum_types::stage_timers::record_cuda_h2d(
                    (bytes_a + bytes_b) as u64,
                    t.elapsed().as_nanos() as u64,
                );
            }
            Ok(())
        })();
        st.d_a = d_a;
        st.cap_a = cap_a;
        st.d_b = d_b;
        st.cap_b = cap_b;
        st.d_c = d_c;
        st.cap_c = cap_c;
        setup_res?;

        let mut m_u32 = m as u32;
        let mut n_u32 = n as u32;
        let mut k_u32 = k as u32;
        let mut params: [*mut c_void; 6] = [
            (&raw mut d_a).cast(),
            (&raw mut d_b).cast(),
            (&raw mut d_c).cast(),
            (&raw mut m_u32).cast(),
            (&raw mut n_u32).cast(),
            (&raw mut k_u32).cast(),
        ];

        let grid_x = (n as u32).div_ceil(16);
        let grid_y = (m as u32).div_ceil(16);

        let mut c_out = vec![0.0_f64; m * n];
        check_cu(
            unsafe {
                (self.api.cu_launch_kernel)(
                    func,
                    grid_x,
                    grid_y,
                    1,
                    16,
                    16,
                    1,
                    0,
                    std::ptr::null_mut(),
                    params.as_mut_ptr(),
                    std::ptr::null_mut(),
                )
            },
            "cuLaunchKernel(dgemm)",
        )?;
        check_cu(
            unsafe { (self.api.cu_ctx_synchronize)() },
            "cuCtxSynchronize",
        )?;
        let t_d2h = quantum_types::stage_timers::timers_enabled().then(Instant::now);
        check_cu(
            unsafe { (self.api.cu_memcpy_dtoh)(c_out.as_mut_ptr().cast(), d_c, bytes_c) },
            "cuMemcpyDtoH C",
        )?;
        if let Some(t) = t_d2h {
            quantum_types::stage_timers::record_cuda_d2h(
                bytes_c as u64,
                t.elapsed().as_nanos() as u64,
            );
        }

        st.kernel_launches += 1;
        st.dgemm_calls += 1;
        st.bytes_htod += (bytes_a + bytes_b) as u64;
        st.bytes_dtoh += bytes_c as u64;
        st.gpu_compute_ms += t0.elapsed().as_secs_f64() * 1000.0;
        Ok(c_out)
    }

    /// Execute row-major FP64 matrix multiplication $C(m \times n) = A(m \times k) \cdot B(k \times n)$ on CUDA GPU.
    /// Automatically chunks large matrices into row-bands so each kernel launch stays well under
    /// Windows WDDM TDR watchdog limits (< 200 ms per launch).
    pub fn dgemm_row_major(
        &self,
        a: &[f64],
        b: &[f64],
        m: usize,
        k: usize,
        n: usize,
    ) -> Result<Vec<f64>> {
        const TDR_SAFE_MKN_BUDGET: usize = 64_000_000;
        let total_work = m.saturating_mul(k).saturating_mul(n);
        if total_work > TDR_SAFE_MKN_BUDGET && m > 16 {
            let band_rows = (TDR_SAFE_MKN_BUDGET / (k.saturating_mul(n)).max(1))
                .max(16)
                .min(m);
            let mut c_out = Vec::with_capacity(m * n);
            let mut row_start = 0;
            while row_start < m {
                let row_end = (row_start + band_rows).min(m);
                let chunk_m = row_end - row_start;
                let a_slice = &a[row_start * k..row_end * k];
                let chunk_c = self.launch_dgemm_kernel(self.dgemm_fn, a_slice, b, chunk_m, k, n)?;
                c_out.extend_from_slice(&chunk_c);
                row_start = row_end;
            }
            Ok(c_out)
        } else {
            self.launch_dgemm_kernel(self.dgemm_fn, a, b, m, k, n)
        }
    }

    /// Execute row-major FP64 transposed-A multiplication $C(m \times n) = A(k \times m)^T \cdot B(k \times n)$ on CUDA GPU.
    pub fn dgemm_at_b_row_major(
        &self,
        a: &[f64],
        b: &[f64],
        m: usize,
        k: usize,
        n: usize,
    ) -> Result<Vec<f64>> {
        self.launch_dgemm_kernel(self.dgemm_at_b_fn, a, b, m, k, n)
    }

    /// Execute row-wise inner product $y_r = \sum_c A_{r,c} B_{r,c}$ on CUDA GPU.
    pub fn row_dot_row_major(
        &self,
        a: &[f64],
        b: &[f64],
        rows: usize,
        cols: usize,
    ) -> Result<Vec<f64>> {
        if rows == 0 || cols == 0 {
            return Ok(vec![0.0; rows]);
        }
        let t0 = Instant::now();
        let mut st = self
            .state
            .lock()
            .map_err(|e| EngineError::Numerical(format!("CUDA mutex poisoned: {e}")))?;
        check_cu(
            unsafe { (self.api.cu_ctx_set_current)(self.ctx) },
            "cuCtxSetCurrent",
        )?;

        let bytes_ab = rows * cols * std::mem::size_of::<f64>();
        let bytes_out = rows * std::mem::size_of::<f64>();

        let mut d_a = st.d_a;
        let mut cap_a = st.cap_a;
        let mut d_b = st.d_b;
        let mut cap_b = st.cap_b;
        let mut d_c = st.d_c;
        let mut cap_c = st.cap_c;

        let setup_res = (|| -> Result<()> {
            self.ensure_buf(&mut d_a, &mut cap_a, bytes_ab, "cuMemAlloc row_dot A")?;
            self.ensure_buf(&mut d_b, &mut cap_b, bytes_ab, "cuMemAlloc row_dot B")?;
            self.ensure_buf(&mut d_c, &mut cap_c, bytes_out, "cuMemAlloc row_dot out")?;
            let t_h2d = quantum_types::stage_timers::timers_enabled().then(Instant::now);
            check_cu(
                unsafe { (self.api.cu_memcpy_htod)(d_a, a.as_ptr().cast(), bytes_ab) },
                "cuMemcpyHtoD A",
            )?;
            check_cu(
                unsafe { (self.api.cu_memcpy_htod)(d_b, b.as_ptr().cast(), bytes_ab) },
                "cuMemcpyHtoD B",
            )?;
            if let Some(t) = t_h2d {
                quantum_types::stage_timers::record_cuda_h2d(
                    (2 * bytes_ab) as u64,
                    t.elapsed().as_nanos() as u64,
                );
            }
            Ok(())
        })();
        st.d_a = d_a;
        st.cap_a = cap_a;
        st.d_b = d_b;
        st.cap_b = cap_b;
        st.d_c = d_c;
        st.cap_c = cap_c;
        setup_res?;

        let mut rows_u32 = rows as u32;
        let mut cols_u32 = cols as u32;
        let mut params: [*mut c_void; 5] = [
            (&raw mut d_a).cast(),
            (&raw mut d_b).cast(),
            (&raw mut d_c).cast(),
            (&raw mut rows_u32).cast(),
            (&raw mut cols_u32).cast(),
        ];
        let grid_x = (rows as u32).div_ceil(256);
        let mut out = vec![0.0_f64; rows];
        check_cu(
            unsafe {
                (self.api.cu_launch_kernel)(
                    self.row_dot_fn,
                    grid_x,
                    1,
                    1,
                    256,
                    1,
                    1,
                    0,
                    std::ptr::null_mut(),
                    params.as_mut_ptr(),
                    std::ptr::null_mut(),
                )
            },
            "cuLaunchKernel(row_dot_f64)",
        )?;
        check_cu(
            unsafe { (self.api.cu_ctx_synchronize)() },
            "cuCtxSynchronize",
        )?;
        let t_d2h = quantum_types::stage_timers::timers_enabled().then(Instant::now);
        check_cu(
            unsafe { (self.api.cu_memcpy_dtoh)(out.as_mut_ptr().cast(), d_c, bytes_out) },
            "cuMemcpyDtoH row_dot",
        )?;
        if let Some(t) = t_d2h {
            quantum_types::stage_timers::record_cuda_d2h(
                bytes_out as u64,
                t.elapsed().as_nanos() as u64,
            );
        }

        st.kernel_launches += 1;
        st.bytes_htod += (2 * bytes_ab) as u64;
        st.bytes_dtoh += bytes_out as u64;
        st.gpu_compute_ms += t0.elapsed().as_secs_f64() * 1000.0;
        Ok(out)
    }
}

impl Drop for CudaComputeBackend {
    fn drop(&mut self) {
        unsafe {
            let _ = (self.api.cu_ctx_set_current)(self.ctx);
            if let Ok(st) = self.state.lock() {
                if st.d_a != 0 {
                    let _ = (self.api.cu_mem_free)(st.d_a);
                }
                if st.d_b != 0 {
                    let _ = (self.api.cu_mem_free)(st.d_b);
                }
                if st.d_c != 0 {
                    let _ = (self.api.cu_mem_free)(st.d_c);
                }
            }
            let _ = (self.api.cu_module_unload)(self.module);
            let _ = (self.api.cu_ctx_destroy)(self.ctx);
        }
    }
}

impl ComputeBackend for CudaComputeBackend {
    fn capabilities(&self) -> &DeviceCapabilities {
        &self.caps
    }

    fn matmul(&self, a: &Matrix64, b: &Matrix64) -> Result<Matrix64> {
        let (m, k) = (a.nrows(), a.ncols());
        let (kb, n) = (b.nrows(), b.ncols());
        if k != kb {
            return Err(EngineError::LinearAlgebra(format!(
                "CUDA matmul dimension mismatch: {m}x{k} vs {kb}x{n}"
            )));
        }
        let a_flat = flatten_row_major(a);
        let b_flat = flatten_row_major(b);
        let c_flat = self.dgemm_row_major(&a_flat, &b_flat, m, k, n)?;
        Matrix64::from_row_major(m, n, &c_flat)
    }

    fn matmul_at_b(&self, a: &Matrix64, b: &Matrix64) -> Result<Matrix64> {
        let (k, m) = (a.nrows(), a.ncols());
        let (kb, n) = (b.nrows(), b.ncols());
        if k != kb {
            return Err(EngineError::LinearAlgebra(format!(
                "CUDA matmul_at_b dimension mismatch: {k}x{m}^T vs {kb}x{n}"
            )));
        }
        let a_flat = flatten_row_major(a);
        let b_flat = flatten_row_major(b);
        let c_flat = self.dgemm_at_b_row_major(&a_flat, &b_flat, m, k, n)?;
        Matrix64::from_row_major(m, n, &c_flat)
    }

    fn row_dot(&self, a: &Matrix64, b: &Matrix64) -> Result<Vec<f64>> {
        let (rows, cols) = (a.nrows(), a.ncols());
        if b.nrows() != rows || b.ncols() != cols {
            return Err(EngineError::LinearAlgebra(format!(
                "CUDA row_dot dimension mismatch: {rows}x{cols} vs {}x{}",
                b.nrows(),
                b.ncols()
            )));
        }
        let a_flat = flatten_row_major(a);
        let b_flat = flatten_row_major(b);
        self.row_dot_row_major(&a_flat, &b_flat, rows, cols)
    }

    fn symmetric_eigh(&self, a: &Matrix64) -> Result<SymmetricEigen> {
        self.cpu_fallback.symmetric_eigh(a)
    }

    fn gpu_telemetry(&self) -> Option<GpuTelemetry> {
        let st = self.state.lock().ok()?;
        Some(GpuTelemetry {
            device_name: self.caps.device_name.clone(),
            kernel_launches: st.kernel_launches,
            dgemm_calls: st.dgemm_calls,
            bytes_htod: st.bytes_htod,
            bytes_dtoh: st.bytes_dtoh,
            gpu_compute_ms: st.gpu_compute_ms,
        })
    }
}

fn flatten_row_major(m: &Matrix64) -> Vec<f64> {
    let (rows, cols) = (m.nrows(), m.ncols());
    let mut flat = Vec::with_capacity(rows * cols);
    for r in 0..rows {
        for c in 0..cols {
            flat.push(m.get(r, c));
        }
    }
    flat
}

fn check_cu(code: CuResult, op: &str) -> Result<()> {
    if code == CUDA_SUCCESS {
        Ok(())
    } else {
        Err(EngineError::Numerical(format!(
            "CUDA driver error {code} in {op}"
        )))
    }
}
