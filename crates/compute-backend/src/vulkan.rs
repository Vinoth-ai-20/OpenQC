//! Headless Vulkan 1.1+ GPU capability discovery and FP64 (`shaderFloat64`) validation
//! via runtime `vulkan-1.dll` / `libvulkan.so.1` loading.

use std::ffi::c_void;
use std::ptr;

use crate::dynlib::{DynamicLib, cstr_buf_to_string};

type VkResult = i32;
type VkInstance = *mut c_void;
type VkPhysicalDevice = *mut c_void;
const VK_SUCCESS: VkResult = 0;

#[repr(C)]
struct VkApplicationInfo {
    s_type: i32,
    p_next: *const c_void,
    p_application_name: *const u8,
    application_version: u32,
    p_engine_name: *const u8,
    engine_version: u32,
    api_version: u32,
}

#[repr(C)]
struct VkInstanceCreateInfo {
    s_type: i32,
    p_next: *const c_void,
    flags: u32,
    p_application_info: *const VkApplicationInfo,
    enabled_layer_count: u32,
    pp_enabled_layer_names: *const *const u8,
    enabled_extension_count: u32,
    pp_enabled_extension_names: *const *const u8,
}

#[repr(C)]
#[derive(Clone, Copy)]
struct VkPhysicalDeviceLimits {
    _raw: [u8; 504],
}

#[repr(C)]
#[derive(Clone, Copy)]
struct VkPhysicalDeviceSparseProperties {
    _raw: [u32; 5],
}

#[repr(C)]
#[derive(Clone, Copy)]
struct VkPhysicalDeviceProperties {
    api_version: u32,
    driver_version: u32,
    vendor_id: u32,
    device_id: u32,
    device_type: u32,
    device_name: [u8; 256],
    pipeline_cache_uuid: [u8; 16],
    limits: VkPhysicalDeviceLimits,
    sparse_properties: VkPhysicalDeviceSparseProperties,
}

#[repr(C)]
#[derive(Clone, Copy)]
struct VkPhysicalDeviceFeatures {
    // 55 VkBool32 fields in Vulkan 1.0 spec; `shaderFloat64` is at index 51
    bools: [u32; 55],
}

impl Default for VkPhysicalDeviceFeatures {
    fn default() -> Self {
        Self { bools: [0; 55] }
    }
}

#[repr(C)]
#[derive(Clone, Copy, Default)]
struct VkMemoryType {
    property_flags: u32,
    heap_index: u32,
}

#[repr(C)]
#[derive(Clone, Copy, Default)]
struct VkMemoryHeap {
    size: u64,
    flags: u32,
}

#[repr(C)]
#[derive(Clone, Copy)]
struct VkPhysicalDeviceMemoryProperties {
    memory_type_count: u32,
    memory_types: [VkMemoryType; 32],
    memory_heap_count: u32,
    memory_heaps: [VkMemoryHeap; 16],
}

#[repr(C)]
#[derive(Clone, Copy, Default)]
struct VkQueueFamilyProperties {
    queue_flags: u32,
    queue_count: u32,
    timestamp_valid_bits: u32,
    min_image_transfer_granularity: [u32; 3],
}

/// Discovered physical Vulkan device with FP64 & Compute queue diagnostics.
#[derive(Debug, Clone)]
pub struct VulkanDeviceInfo {
    pub device_name: String,
    pub vendor_id: u32,
    pub api_version: String,
    pub device_type: &'static str,
    pub supports_fp64: bool,
    pub has_compute_queue: bool,
    pub device_local_vram_bytes: u64,
}

/// Probe physical Vulkan devices cleanly via `vulkan-1.dll` / `libvulkan.so.1`.
#[must_use]
pub fn probe_vulkan_devices() -> Vec<VulkanDeviceInfo> {
    let Some(lib) = DynamicLib::open_any(&["vulkan-1.dll", "libvulkan.so.1", "libvulkan.so"]) else {
        return Vec::new();
    };
    unsafe {
        let Some(vk_create_instance): Option<
            unsafe extern "system" fn(
                *const VkInstanceCreateInfo,
                *const c_void,
                *mut VkInstance,
            ) -> VkResult,
        > = lib.symbol("vkCreateInstance")
        else {
            return Vec::new();
        };
        let Some(vk_destroy_instance): Option<
            unsafe extern "system" fn(VkInstance, *const c_void),
        > = lib.symbol("vkDestroyInstance")
        else {
            return Vec::new();
        };
        let Some(vk_enum_phys): Option<
            unsafe extern "system" fn(VkInstance, *mut u32, *mut VkPhysicalDevice) -> VkResult,
        > = lib.symbol("vkEnumeratePhysicalDevices")
        else {
            return Vec::new();
        };
        let Some(vk_get_props): Option<
            unsafe extern "system" fn(VkPhysicalDevice, *mut VkPhysicalDeviceProperties),
        > = lib.symbol("vkGetPhysicalDeviceProperties")
        else {
            return Vec::new();
        };
        let Some(vk_get_feats): Option<
            unsafe extern "system" fn(VkPhysicalDevice, *mut VkPhysicalDeviceFeatures),
        > = lib.symbol("vkGetPhysicalDeviceFeatures")
        else {
            return Vec::new();
        };
        let Some(vk_get_mem): Option<
            unsafe extern "system" fn(VkPhysicalDevice, *mut VkPhysicalDeviceMemoryProperties),
        > = lib.symbol("vkGetPhysicalDeviceMemoryProperties")
        else {
            return Vec::new();
        };
        let Some(vk_get_qf): Option<
            unsafe extern "system" fn(VkPhysicalDevice, *mut u32, *mut VkQueueFamilyProperties),
        > = lib.symbol("vkGetPhysicalDeviceQueueFamilyProperties")
        else {
            return Vec::new();
        };

        let app_info = VkApplicationInfo {
            s_type: 0, // VK_STRUCTURE_TYPE_APPLICATION_INFO
            p_next: ptr::null(),
            p_application_name: c"OpenQC-RS".as_ptr().cast(),
            application_version: 1,
            p_engine_name: c"OpenQC-RS".as_ptr().cast(),
            engine_version: 1,
            api_version: (1 << 22) | (1 << 12), // Vulkan 1.1
        };
        let inst_info = VkInstanceCreateInfo {
            s_type: 1, // VK_STRUCTURE_TYPE_INSTANCE_CREATE_INFO
            p_next: ptr::null(),
            flags: 0,
            p_application_info: &app_info,
            enabled_layer_count: 0,
            pp_enabled_layer_names: ptr::null(),
            enabled_extension_count: 0,
            pp_enabled_extension_names: ptr::null(),
        };
        let mut instance: VkInstance = ptr::null_mut();
        if vk_create_instance(&inst_info, ptr::null(), &mut instance) != VK_SUCCESS
            || instance.is_null()
        {
            return Vec::new();
        }

        let mut dev_count = 0u32;
        if vk_enum_phys(instance, &mut dev_count, ptr::null_mut()) != VK_SUCCESS || dev_count == 0
        {
            vk_destroy_instance(instance, ptr::null());
            return Vec::new();
        }
        let mut devs = vec![ptr::null_mut(); dev_count as usize];
        if vk_enum_phys(instance, &mut dev_count, devs.as_mut_ptr()) != VK_SUCCESS {
            vk_destroy_instance(instance, ptr::null());
            return Vec::new();
        }

        let mut out = Vec::with_capacity(devs.len());
        for dev in devs {
            let mut props: VkPhysicalDeviceProperties = std::mem::zeroed();
            vk_get_props(dev, &mut props);

            let mut feats = VkPhysicalDeviceFeatures::default();
            vk_get_feats(dev, &mut feats);

            let mut mem: VkPhysicalDeviceMemoryProperties = std::mem::zeroed();
            vk_get_mem(dev, &mut mem);
            let mut vram = 0u64;
            for heap in mem
                .memory_heaps
                .iter()
                .take((mem.memory_heap_count as usize).min(16))
            {
                if (heap.flags & 1) != 0 {
                    vram = vram.max(heap.size);
                }
            }

            let mut qf_count = 0u32;
            vk_get_qf(dev, &mut qf_count, ptr::null_mut());
            let mut qfs = vec![VkQueueFamilyProperties::default(); qf_count as usize];
            if qf_count > 0 {
                vk_get_qf(dev, &mut qf_count, qfs.as_mut_ptr());
            }
            let has_compute = qfs.iter().any(|q| (q.queue_flags & 0x2) != 0);

            let major = (props.api_version >> 22) & 0x7f;
            let minor = (props.api_version >> 12) & 0x3ff;
            let patch = props.api_version & 0xfff;
            let dtype = match props.device_type {
                1 => "IntegratedGpu",
                2 => "DiscreteGpu",
                3 => "VirtualGpu",
                4 => "Cpu",
                _ => "Other",
            };

            out.push(VulkanDeviceInfo {
                device_name: cstr_buf_to_string(&props.device_name),
                vendor_id: props.vendor_id,
                api_version: format!("{major}.{minor}.{patch}"),
                device_type: dtype,
                supports_fp64: feats.bools[51] != 0,
                has_compute_queue: has_compute,
                device_local_vram_bytes: vram,
            });
        }

        vk_destroy_instance(instance, ptr::null());
        out
    }
}
