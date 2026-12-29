//! NVIDIA GPUs through their driver, which is loaded when first needed. Nothing of CUDA has to be
//! installed, linked or shipped: the few kernels that are needed are written here in PTX, which the
//! driver translates for the card at hand.
use crate::gpu::{Device, Factor};
use crate::product::Scaled;
use faer::linalg::triangular_inverse::invert_lower_triangular;
use faer::{MatMut, Par, c32};
use std::ffi::{CStr, c_char, c_int, c_uint, c_void};
use std::fmt::Write;
use std::ops::Range;
use std::ptr::null_mut;
use std::sync::{Mutex, OnceLock};

type Handle = *mut c_void;

#[cfg(unix)]
fn find(name: &CStr) -> Option<Handle> {
    #[cfg_attr(target_os = "linux", link(name = "dl"))]
    unsafe extern "C" {
        fn dlopen(path: *const c_char, mode: c_int) -> Handle;
        fn dlsym(library: Handle, name: *const c_char) -> Handle;
    }
    static LIBRARY: OnceLock<usize> = OnceLock::new();
    // SAFETY: plain calls with strings that end in zero. 2 is RTLD_NOW.
    let found = unsafe { dlsym(match *LIBRARY.get_or_init(|| dlopen(c"libcuda.so.1".as_ptr(), 2) as usize) { 0 => return None, l => l as Handle }, name.as_ptr()) };
    (!found.is_null()).then_some(found)
}

#[cfg(windows)]
fn find(name: &CStr) -> Option<Handle> {
    #[link(name = "kernel32")]
    unsafe extern "system" {
        fn LoadLibraryExA(path: *const c_char, file: Handle, flags: u32) -> Handle;
        fn GetProcAddress(library: Handle, name: *const c_char) -> Handle;
    }
    static LIBRARY: OnceLock<usize> = OnceLock::new();
    // SAFETY: as above. 0x800 looks in the system's own directory only.
    let found = unsafe { GetProcAddress(match *LIBRARY.get_or_init(|| LoadLibraryExA(c"nvcuda.dll".as_ptr(), null_mut(), 0x800) as usize) { 0 => return None, l => l as Handle }, name.as_ptr()) };
    (!found.is_null()).then_some(found)
}

/// The functions of the driver that are used, under the names it exports. All return 0 if well.
macro_rules! driver {
    ($($name:ident = $symbol:literal ($($t:ty),*);)*) => {
        struct Driver { $($name: unsafe extern "system" fn($($t),*) -> c_int,)* }
        impl Driver {
            fn load() -> Option<Self> {
                // SAFETY: the signatures are those of cuda.h.
                Some(Self { $($name: unsafe { std::mem::transmute::<Handle, unsafe extern "system" fn($($t),*) -> c_int>(find($symbol)?) },)* })
            }
        }
    };
}

driver! {
    init = c"cuInit"(c_uint);
    device = c"cuDeviceGet"(*mut c_int, c_int);
    memory = c"cuDeviceTotalMem_v2"(*mut usize, c_int);
    retain = c"cuDevicePrimaryCtxRetain"(*mut Handle, c_int);
    current = c"cuCtxSetCurrent"(Handle);
    load = c"cuModuleLoadData"(*mut Handle, *const c_char);
    function = c"cuModuleGetFunction"(*mut Handle, Handle, *const c_char);
    launch = c"cuLaunchKernel"(Handle, c_uint, c_uint, c_uint, c_uint, c_uint, c_uint, c_uint, Handle, *mut *const c_void, *mut Handle);
    take = c"cuMemAlloc_v2"(*mut u64, usize);
    free = c"cuMemFree_v2"(u64);
    take_host = c"cuMemHostAlloc"(*mut Handle, usize, c_uint);
    free_host = c"cuMemFreeHost"(Handle);
    copy = c"cuMemcpy2DAsync_v2"(*const Copy2d, Handle);
    stream = c"cuStreamCreate"(*mut Handle, c_uint);
    finish = c"cuStreamSynchronize"(Handle);
    end_stream = c"cuStreamDestroy_v2"(Handle);
    event = c"cuEventCreate"(*mut Handle, c_uint);
    record = c"cuEventRecord"(Handle, Handle);
    await_event = c"cuEventSynchronize"(Handle);
    end_event = c"cuEventDestroy_v2"(Handle);
}

/// One side of a copy, and the whole, as CUDA_MEMCPY2D has them.
#[repr(C)]
struct Side {
    x: usize,
    y: usize,
    /// 1 is the host, 2 the device.
    kind: c_uint,
    host: Handle,
    device: u64,
    array: Handle,
    pitch: usize,
}
#[repr(C)]
struct Copy2d {
    from: Side,
    to: Side,
    width: usize,
    height: usize,
}

/// Rows and columns that one group of threads works on, 16 x 16 of them with 4 x 4 numbers each,
/// and columns of the panel that are in shared memory at a time.
const TILE: usize = 64;
const THREADS: usize = 16;
const EACH: usize = 4;
const DEPTH: usize = 16;

/// C -= A B^T for complex numbers without conjugation, where tiles above the diagonal of C are left
/// out, or with `whole` C = A B^T. Each has its own number of numbers from one column to the next.
/// A and B have `width` columns.
///
/// All threads of a group load a piece of A for their rows, and one of B for their columns, into shared
/// memory, and then each adds up its own 16 products in registers. The next pieces are asked for
/// before, so that they arrive meanwhile.
fn kernel() -> String {
    // Numbers side by side in vectors of two, 16 bytes.
    const PIECE: usize = TILE * DEPTH * 8;
    // Every thread loads two vectors of each piece: this many columns are covered by the first ones.
    const HALF: usize = THREADS * THREADS / (TILE / 2);
    let mut s = String::new();
    let mut p = |t: std::fmt::Arguments| s.write_fmt(t).unwrap();
    p(format_args!("
.version 6.0
.target sm_50
.address_size 64
.visible .entry update(.param .u64 c, .param .u32 step, .param .u64 a, .param .u32 a_step, .param .u64 b, .param .u32 b_step, .param .u32 width, .param .u32 whole) {{
.shared .align 16 .b8 room[{}];
.reg .f32 %c<32>, %g<16>, %a<8>, %b<12>;
.reg .u32 %r<16>;
.reg .u64 %d<16>;
.reg .pred %above, %last, %whole;
ld.param.u64 %d0, [c];
cvta.to.global.u64 %d0, %d0;
ld.param.u32 %r0, [step];
ld.param.u32 %r2, [width];
ld.param.u32 %r3, [whole];
setp.ne.u32 %whole, %r3, 0;
mov.u32 %r4, %ctaid.x;
mov.u32 %r5, %ctaid.y;
mov.u32 %r6, %tid.x;
mov.u32 %r7, %tid.y;
setp.lt.u32 %above, %r4, %r5;
or.pred %above, %above, %whole;
xor.pred %above, %above, %whole;
@%above bra END;
mul.lo.u32 %r4, %r4, {TILE}; // first row and column
mul.lo.u32 %r5, %r5, {TILE};
mul.wide.u32 %d1, %r0, 8; // bytes per column
mad.lo.u32 %r8, %r7, {THREADS}, %r6; // number of the thread
mov.u32 %r9, room;
mad.lo.u32 %r10, %r8, 16, %r9; // where its vectors go
rem.u32 %r11, %r8, {};
div.u32 %r12, %r8, {};
shl.b32 %r11, %r11, 1; // rows down from the first, and columns, where they come from
ld.param.u64 %d3, [a];
cvta.to.global.u64 %d3, %d3;
ld.param.u32 %r1, [a_step];
mul.wide.u32 %d2, %r12, %r1;
add.u32 %r13, %r11, %r4;
cvt.u64.u32 %d5, %r13;
add.u64 %d5, %d5, %d2;
shl.b64 %d5, %d5, 3;
add.u64 %d3, %d3, %d5;
mul.wide.u32 %d6, %r1, {};
add.u64 %d6, %d6, %d3;
mul.wide.u32 %d8, %r1, {};
ld.param.u64 %d4, [b];
cvta.to.global.u64 %d4, %d4;
ld.param.u32 %r1, [b_step];
mul.wide.u32 %d2, %r12, %r1;
add.u32 %r13, %r11, %r5;
cvt.u64.u32 %d5, %r13;
add.u64 %d5, %d5, %d2;
shl.b64 %d5, %d5, 3;
add.u64 %d4, %d4, %d5;
mul.wide.u32 %d7, %r1, {};
add.u64 %d7, %d7, %d4;
mul.wide.u32 %d9, %r1, {};
mad.lo.u32 %r14, %r6, {}, %r9; // its rows and its columns in shared memory
mad.lo.u32 %r15, %r7, {}, %r9;
", 2 * PIECE, TILE / 2, TILE / 2, 8 * HALF, 8 * DEPTH, 8 * HALF, 8 * DEPTH, 8 * EACH, 8 * EACH));
    for i in 0..2 * EACH * EACH {
        p(format_args!("mov.f32 %c{i}, 0f00000000;\n"));
    }
    let four = |r: char, i: usize| format!("{{%{r}{}, %{r}{}, %{r}{}, %{r}{}}}", i, i + 1, i + 2, i + 3);
    let fetch: String = [3, 6, 4, 7].iter().enumerate().map(|(i, d)| format!("ld.global.v4.f32 {}, [%d{d}];\n", four('g', 4 * i))).collect();
    p(format_args!("{fetch}LOOP:\n"));
    for i in 0..4 {
        p(format_args!("st.shared.v4.f32 [%r10+{}], {};\n", i * PIECE / 2, four('g', 4 * i)));
    }
    p(format_args!("bar.sync 0;\nsub.u32 %r2, %r2, {DEPTH};\nsetp.eq.u32 %last, %r2, 0;\n@%last bra WORK;\n"));
    for (d, step) in [(3, 8), (6, 8), (4, 9), (7, 9)] {
        p(format_args!("add.u64 %d{d}, %d{d}, %d{step};\n"));
    }
    p(format_args!("{fetch}WORK:\n"));
    for l in 0..DEPTH {
        for v in 0..EACH / 2 {
            let at = l * TILE * 8 + v * 16;
            p(format_args!("ld.shared.v4.f32 {}, [%r14+{at}];\nld.shared.v4.f32 {}, [%r15+{}];\n", four('a', 4 * v), four('b', 4 * v), PIECE + at));
        }
        for j in 0..EACH {
            // Real and imaginary part of the number from the columns, and the latter negated.
            let (re, im, minus) = (2 * j, 2 * j + 1, 2 * EACH + j);
            p(format_args!("neg.f32 %b{minus}, %b{im};\n"));
            for (part, x, y) in [(0, re, im), (1, minus, re)] {
                for i in 0..EACH {
                    let c = 2 * (j * EACH + i);
                    let a = 2 * i + part;
                    p(format_args!("fma.rn.f32 %c{c}, %a{a}, %b{x}, %c{c};\nfma.rn.f32 %c{}, %a{a}, %b{y}, %c{};\n", c + 1, c + 1));
                }
            }
        }
    }
    p(format_args!("
bar.sync 0;
@!%last bra LOOP;
mad.lo.u32 %r4, %r6, {EACH}, %r4;
mad.lo.u32 %r5, %r7, {EACH}, %r5;
mul.wide.u32 %d2, %r5, %r0;
cvt.u64.u32 %d3, %r4;
add.u64 %d2, %d2, %d3;
shl.b64 %d2, %d2, 3;
add.u64 %d2, %d2, %d0;
"));
    for j in 0..EACH {
        for v in 0..EACH / 2 {
            p(format_args!("ld.global.v4.f32 {}, [%d2+{}];\n", four('a', 0), 16 * v));
            for x in 0..4 {
                let c = 2 * j * EACH + 4 * v + x;
                p(format_args!("sub.f32 %a{x}, %a{x}, %c{c};\nselp.f32 %a{x}, %c{c}, %a{x}, %whole;\n"));
            }
            p(format_args!("st.global.v4.f32 [%d2+{}], {};\n", 16 * v, four('a', 0)));
        }
        p(format_args!("add.u64 %d2, %d2, %d1;\n"));
    }
    p(format_args!("END:\nret;\n}}\n"));
    s
}

/// Columns of the factor that are applied at a time to `SIDE` vectors, rows that one group of threads
/// works on, and columns that it does in the transposed product.
const BLOCK: usize = 256;
const SIDE: usize = 4;
const ROWS: usize = 128;
const FEW: usize = 4;

/// Products of a matrix `m` of `BLOCK` columns and `rows` rows with `SIDE` vectors: to `out`, which
/// is cleared before if `keep` is 0, `sign` M x is added by `down` and `sign` M^T x by `up`. Vectors
/// are `next` numbers apart.
fn products() -> String {
    let mut s = String::new();
    let mut p = |t: std::fmt::Arguments| s.write_fmt(t).unwrap();
    // Adds a x to the sum c, all by the number of their first register.
    let add = |c: usize, a: usize, x: usize| {
        let minus = a / 2;
        format!("fma.rn.f32 %c{c}, %a{a}, %b{x}, %c{c};\nfma.rn.f32 %c{}, %a{a}, %b{}, %c{};\nfma.rn.f32 %c{c}, %n{minus}, %b{}, %c{c};\nfma.rn.f32 %c{}, %a{}, %b{x}, %c{};\n", c + 1, x + 1, c + 1, x + 1, c + 1, a + 1, c + 1)
    };
    let start = |name: &str, room: usize| format!("
.visible .entry {name}(.param .u64 m, .param .u32 step, .param .u64 x, .param .u64 out, .param .u32 next, .param .u32 rows, .param .u32 keep, .param .f32 sign) {{
.shared .align 16 .b8 room[{room}];
.reg .f32 %a<{}>, %n<8>, %b<{}>, %c<{}>, %s, %y<2>;
.reg .u32 %r<16>;
.reg .u64 %d<16>;
.reg .pred %out, %clear;
ld.param.u64 %d0, [m];
cvta.to.global.u64 %d0, %d0;
ld.param.u32 %r0, [step];
mul.wide.u32 %d1, %r0, 8;
ld.param.u64 %d2, [x];
cvta.to.global.u64 %d2, %d2;
ld.param.u64 %d3, [out];
cvta.to.global.u64 %d3, %d3;
ld.param.u32 %r1, [next];
mul.wide.u32 %d4, %r1, 8;
ld.param.u32 %r2, [rows];
ld.param.u32 %r3, [keep];
setp.eq.u32 %clear, %r3, 0;
ld.param.f32 %s, [sign];
mov.u32 %r4, %ctaid.x;
mov.u32 %r5, %tid.x;
mov.u32 %r6, room;
", 2 * 8, 2 * SIDE, 2 * FEW * SIDE);
    p(format_args!("{}", start("down", BLOCK * SIDE * 8)));
    // The vectors go to shared memory, those numbers together that belong to one column.
    for part in 0..BLOCK / ROWS {
        p(format_args!("add.u32 %r7, %r5, {};\nmul.wide.u32 %d5, %r7, 8;\nadd.u64 %d5, %d5, %d2;\nmad.lo.u32 %r8, %r7, {}, %r6;\n", part * ROWS, 8 * SIDE));
        for q in 0..SIDE {
            p(format_args!("ld.global.v2.f32 {{%b0, %b1}}, [%d5];\nst.shared.v2.f32 [%r8+{}], {{%b0, %b1}};\nadd.u64 %d5, %d5, %d4;\n", 8 * q));
        }
    }
    p(format_args!("bar.sync 0;\nmad.lo.u32 %r4, %r4, {ROWS}, %r5;\nsetp.ge.u32 %out, %r4, %r2;\n@%out bra END;\nmul.wide.u32 %d5, %r4, 8;\nadd.u64 %d6, %d0, %d5;\nmov.u32 %r7, {BLOCK};\n"));
    for c in 0..2 * SIDE {
        p(format_args!("mov.f32 %c{c}, 0f00000000;\n"));
    }
    p(format_args!("LOOP:\n"));
    for l in 0..8 {
        p(format_args!("ld.global.v2.f32 {{%a{}, %a{}}}, [%d6];\nadd.u64 %d6, %d6, %d1;\n", 2 * l, 2 * l + 1));
    }
    for l in 0..8 {
        p(format_args!("neg.f32 %n{l}, %a{};\n", 2 * l + 1));
        for v in 0..SIDE / 2 {
            let b = 4 * v;
            p(format_args!("ld.shared.v4.f32 {{%b{b}, %b{}, %b{}, %b{}}}, [%r6+{}];\n", b + 1, b + 2, b + 3, 8 * SIDE * l + 16 * v));
        }
        for q in 0..SIDE {
            p(format_args!("{}", add(2 * q, 2 * l, 2 * q)));
        }
    }
    p(format_args!("add.u32 %r6, %r6, {};\nsub.u32 %r7, %r7, 8;\nsetp.ne.u32 %out, %r7, 0;\n@%out bra LOOP;\nadd.u64 %d5, %d5, %d3;\n", 8 * 8 * SIDE));
    for q in 0..SIDE {
        p(format_args!("ld.global.v2.f32 {{%y0, %y1}}, [%d5];\n"));
        for i in 0..2 {
            p(format_args!("selp.f32 %y{i}, 0f00000000, %y{i}, %clear;\nfma.rn.f32 %y{i}, %s, %c{}, %y{i};\n", 2 * q + i));
        }
        p(format_args!("st.global.v2.f32 [%d5], {{%y0, %y1}};\nadd.u64 %d5, %d5, %d4;\n"));
    }
    p(format_args!("END:\nret;\n}}\n"));

    // Every thread adds up its rows for a few columns, and then as many as there are sums collect them.
    let sums = 2 * FEW * SIDE;
    p(format_args!("{}", start("up", ROWS * sums * 4)));
    p(format_args!("mul.lo.u32 %r4, %r4, {FEW};\nmul.wide.u32 %d5, %r4, 8;\nadd.u64 %d3, %d3, %d5;\nmul.wide.u32 %d6, %r4, %r0;\nmul.wide.u32 %d7, %r5, 8;\nshl.b64 %d6, %d6, 3;\nadd.u64 %d6, %d6, %d0;\nadd.u64 %d6, %d6, %d7;\nadd.u64 %d2, %d2, %d7;\nmov.u32 %r7, %r5;\n"));
    for c in 0..sums {
        p(format_args!("mov.f32 %c{c}, 0f00000000;\n"));
    }
    p(format_args!("LOOP:\nsetp.ge.u32 %out, %r7, %r2;\n@%out bra DONE;\nmov.u64 %d8, %d2;\nmov.u64 %d9, %d6;\n"));
    for q in 0..SIDE {
        p(format_args!("ld.global.v2.f32 {{%b{}, %b{}}}, [%d8];\nadd.u64 %d8, %d8, %d4;\n", 2 * q, 2 * q + 1));
    }
    for l in 0..FEW {
        p(format_args!("ld.global.v2.f32 {{%a{}, %a{}}}, [%d9];\nadd.u64 %d9, %d9, %d1;\n", 2 * l, 2 * l + 1));
    }
    for l in 0..FEW {
        p(format_args!("neg.f32 %n{l}, %a{};\n", 2 * l + 1));
        for q in 0..SIDE {
            p(format_args!("{}", add(2 * (l * SIDE + q), 2 * l, 2 * q)));
        }
    }
    p(format_args!("add.u32 %r7, %r7, {ROWS};\nadd.u64 %d2, %d2, {};\nadd.u64 %d6, %d6, {};\nbra LOOP;\nDONE:\nmad.lo.u32 %r8, %r5, {}, %r6;\n", 8 * ROWS, 8 * ROWS, 4 * sums));
    for c in 0..sums {
        p(format_args!("st.shared.f32 [%r8+{}], %c{c};\n", 4 * c));
    }
    p(format_args!("bar.sync 0;\nsetp.ge.u32 %out, %r5, {sums};\n@%out bra END;\nmad.lo.u32 %r8, %r5, 4, %r6;\nmov.f32 %c0, 0f00000000;\nmov.u32 %r7, {ROWS};\nSUM:\n"));
    for i in 0..8 {
        p(format_args!("ld.shared.f32 %a{i}, [%r8+{}];\n", 4 * sums * i));
    }
    for i in 0..8 {
        p(format_args!("add.f32 %c0, %c0, %a{i};\n"));
    }
    // Column, vector and part that the number of the thread stands for.
    p(format_args!("add.u32 %r8, %r8, {};\nsub.u32 %r7, %r7, 8;\nsetp.ne.u32 %out, %r7, 0;\n@%out bra SUM;
div.u32 %r9, %r5, {};
rem.u32 %r10, %r5, {};
shr.u32 %r11, %r10, 1;
and.b32 %r10, %r10, 1;
mul.lo.u32 %r11, %r11, %r1;
add.u32 %r11, %r11, %r9;
mul.lo.u32 %r11, %r11, 2;
add.u32 %r11, %r11, %r10;
mul.wide.u32 %d5, %r11, 4;
add.u64 %d5, %d5, %d3;
ld.global.f32 %y0, [%d5];
selp.f32 %y0, 0f00000000, %y0, %clear;
fma.rn.f32 %y0, %s, %c0, %y0;
st.global.f32 [%d5], %y0;
END:
ret;
}}
", 32 * sums, 2 * SIDE, 2 * SIDE));
    s
}

/// What takes a moment to set up.
struct Ready {
    context: Handle,
    update: Handle,
    down: Handle,
    up: Handle,
}

/// Memory of the device, and as much of the host if asked for.
struct Room {
    host: Handle,
    /// The same if it is ordinary memory, which is slower to copy from but not as scarce as that
    /// which the device can reach on its own.
    plain: Vec<u64>,
    device: u64,
    bytes: usize,
}

impl Room {
    /// One side of a copy: from byte `x` of column `y`, columns being `pitch` bytes apart.
    fn side(&self, host: bool, x: usize, y: usize, pitch: usize) -> Side {
        Side { x, y, kind: if host { 1 } else { 2 }, host: if host { self.host } else { null_mut() }, device: if host { 0 } else { self.device }, array: null_mut(), pitch }
    }
}

struct Cuda {
    driver: Driver,
    device: c_int,
    /// Bytes on the card.
    memory: usize,
    ready: OnceLock<Option<Ready>>,
    /// For the next matrix, as it takes long to get.
    spare: Mutex<Vec<Room>>,
}
// SAFETY: the driver may be called from any thread, and memory is handed out through &mut only.
unsafe impl Send for Cuda {}
unsafe impl Sync for Cuda {}

pub fn open() -> Option<Box<dyn Device>> {
    let driver = Driver::load()?;
    let (mut device, mut memory) = (0, 0);
    // SAFETY: both are there to be written. Fails if there is no card.
    let good = unsafe { (driver.init)(0) == 0 && (driver.device)(&mut device, 0) == 0 && (driver.memory)(&mut memory, device) == 0 };
    good.then(|| Box::new(Cuda { driver, device, memory, ready: OnceLock::new(), spare: Mutex::default() }) as Box<dyn Device>)
}

impl Cuda {
    /// Context and kernel, and this thread told to use them.
    fn ready(&self) -> Option<&Ready> {
        let ready = self.ready.get_or_init(|| {
            let (mut context, mut module, mut found) = (null_mut(), null_mut(), [null_mut(); 3]);
            let text = kernel() + &products() + "\0";
            // SAFETY: handles are written before they are used, and the text ends in zero.
            let good = unsafe {
                (self.driver.retain)(&mut context, self.device) == 0
                    && (self.driver.current)(context) == 0
                    && (self.driver.load)(&mut module, text.as_ptr().cast()) == 0
                    && [c"update", c"down", c"up"].iter().zip(&mut found).all(|(name, f)| (self.driver.function)(f, module, name.as_ptr()) == 0)
            };
            good.then_some(Ready { context, update: found[0], down: found[1], up: found[2] })
        }).as_ref()?;
        // SAFETY: a live context.
        (unsafe { (self.driver.current)(ready.context) } == 0).then_some(ready)
    }

    fn room(&self, bytes: usize, host: bool) -> Option<Room> {
        let mut spare = self.spare.lock().unwrap();
        // One that fits without wasting more than half. Others of about this size are out of date.
        if let Some(i) = (0..spare.len()).filter(|i| (bytes..=2 * bytes).contains(&spare[*i].bytes) && spare[*i].host.is_null() != host).min_by_key(|i| spare[*i].bytes) {
            return Some(spare.swap_remove(i));
        }
        spare.extract_if(.., |r| (bytes / 8..=8 * bytes).contains(&r.bytes)).for_each(|r| self.give_back(r));
        let mut device = 0;
        // SAFETY: written if the call succeeds.
        let mut take = || unsafe { (self.driver.take)(&mut device, bytes) == 0 };
        if !take() {
            spare.drain(..).for_each(|r| self.give_back(r));
            if !take() {
                return None;
            }
        }
        let mut room = Room { host: null_mut(), plain: vec![], device, bytes };
        // SAFETY: as above.
        if host && unsafe { (self.driver.take_host)(&mut room.host, bytes, 0) } != 0 {
            room.plain = vec![0; bytes.div_ceil(8)];
            room.host = room.plain.as_mut_ptr().cast();
        }
        Some(room)
    }

    /// Put away a room for the next time.
    fn keep(&self, r: Room) {
        let mut spare = self.spare.lock().unwrap();
        spare.push(r);
        // Enough for two matrices at once; the largest go first.
        while spare.len() > 8 {
            let i = (0..spare.len()).max_by_key(|i| spare[*i].bytes).unwrap();
            self.give_back(spare.swap_remove(i));
        }
    }

    fn give_back(&self, r: Room) {
        // SAFETY: taken in `room`, and in no use any more.
        unsafe {
            (self.driver.free)(r.device);
            if r.plain.is_empty() && !r.host.is_null() {
                (self.driver.free_host)(r.host);
            }
        }
    }
}

impl Device for Cuda {
    fn suits(&self, unknowns: usize) -> bool {
        let least = match self.ready.get() {
            Some(Some(_)) => 700,
            Some(None) => return false,
            None => crate::gpu::START,
        };
        // Some is always taken by the driver and the screen.
        unknowns >= least && 8.0 * (unknowns as f64).powi(2) < 0.85 * self.memory as f64
    }

    fn rest(&self) {
        if self.ready.get().is_some() && self.ready().is_some() {
            self.spare.lock().unwrap().drain(..).for_each(|r| self.give_back(r));
        }
    }

    /// The processor factors the blocks on the diagonal and inverts them, the device does the rest.
    fn factor<'a>(&'a self, a: &Scaled, _par: Par) -> Option<Box<dyn Factor + 'a>> {
        let n = a.d.len();
        let mut w = self.begin(n)?;
        // On its way while the rest is still being converted.
        for from in (0..n).step_by(CHUNK) {
            let to = (from + CHUNK).min(n);
            crate::solve::par_columns(w.host().subcols_mut(from, to - from), |j, col| {
                let j = from + j;
                for (x, z) in col[j..].iter_mut().zip(a.below(j)) {
                    *x = c32::new(z.re as f32, z.im as f32);
                }
            });
            w.copy(true, from..n, from..to);
        }
        for at in (0..n).step_by(BLOCK) {
            let end = (at + BLOCK).min(n);
            w.invert(at..end);
            if end < n {
                w.columns(at..end);
                // The next block first, so that the processor can go on with it beside the rest.
                let next = (end + BLOCK).min(n);
                w.subtract(end..next);
                w.copy(false, end..next, end..next);
                let mark = w.mark();
                if next < n {
                    w.subtract(next..n);
                }
                w.wait(mark);
            }
            if !w.good {
                return None;
            }
        }
        Some(Box::new(w))
    }
}

/// Columns that are converted and sent at a time.
const CHUNK: usize = 512;

/// One matrix. Whatever is queued is done in order.
struct Job<'a> {
    cuda: &'a Cuda,
    ready: &'a Ready,
    n: usize,
    /// Numbers from one column to the next, on both sides.
    step: usize,
    stream: Handle,
    /// The matrix, the inverses of its blocks on the diagonal, and the last columns that were
    /// finished, in the rows where they belong. Always there until dropped.
    rooms: Vec<Room>,
    good: bool,
}

impl Cuda {
    fn begin(&self, n: usize) -> Option<Job<'_>> {
        let ready = self.ready()?;
        // Whole tiles, which may write past the end.
        let step = n.next_multiple_of(TILE);
        let mut w = Job { cuda: self, ready, n, step, stream: null_mut(), rooms: vec![], good: true };
        for (bytes, host) in [(step * step * 8, true), (n.next_multiple_of(BLOCK) * BLOCK * 8, true), (step * BLOCK * 8, false)] {
            w.rooms.push(self.room(bytes, host)?);
        }
        // SAFETY: written before use.
        (unsafe { (self.driver.stream)(&mut w.stream, 0) } == 0).then_some(w)
    }
}

/// The address of number `i`.
fn at(base: u64, i: usize) -> u64 {
    base + 8 * i as u64
}

impl Job<'_> {
    fn host(&mut self) -> MatMut<'_, c32> {
        // SAFETY: there is room for `step` columns, and any bits make a number.
        unsafe { MatMut::from_raw_parts_mut(self.rooms[0].host.cast::<c32>(), self.n, self.n, 1, self.step as isize) }
    }

    /// Queue a copy of part of the matrix to the device or back.
    fn copy(&mut self, up: bool, rows: Range<usize>, cols: Range<usize>) {
        assert!(rows.start < rows.end && rows.end <= self.n && cols.start < cols.end && cols.end <= self.n);
        let room = &self.rooms[0];
        let side = |host| room.side(host, 8 * rows.start, cols.start, 8 * self.step);
        self.send(Copy2d { from: side(up), to: side(!up), width: 8 * rows.len(), height: cols.len() });
    }

    /// Queue a copy of some bytes from `from` on.
    fn copy_bytes(&mut self, up: bool, room: &Room, from: usize, bytes: usize) {
        assert!(from + bytes <= room.bytes && !room.host.is_null());
        self.send(Copy2d { from: room.side(up, from, 0, from + bytes), to: room.side(!up, from, 0, from + bytes), width: bytes, height: 1 });
    }

    fn send(&mut self, c: Copy2d) {
        // SAFETY: the callers have checked that it is inside the memory on both sides.
        self.good &= unsafe { (self.cuda.driver.copy)(&c, self.stream) } == 0;
    }

    /// Factor a block on the diagonal, and send its inverse over.
    fn invert(&mut self, cols: Range<usize>) {
        const EACH: usize = BLOCK * BLOCK;
        let size = cols.len();
        let mut l = self.host().submatrix_mut(cols.start, cols.start, size, size).to_owned();
        crate::factor::factor(l.as_mut(), Par::Seq);
        // SAFETY: there is as much for each block, any bits make a number, and nothing queued needs it.
        let out = unsafe { std::slice::from_raw_parts_mut(self.rooms[1].host.cast::<c32>().add(cols.start * BLOCK), EACH) };
        out.fill(c32::new(0.0, 0.0));
        invert_lower_triangular(MatMut::from_column_major_slice_mut(out, BLOCK, BLOCK).submatrix_mut(0, 0, size, size), l.as_ref(), Par::Seq);
        let room = self.rooms.swap_remove(1);
        self.copy_bytes(true, &room, cols.start * BLOCK * 8, EACH * 8);
        self.rooms.insert(1, room);
    }

    /// Queue the columns of L below a block on the diagonal: those of the matrix times the transposed
    /// inverse, by way of the third room.
    fn columns(&mut self, cols: Range<usize>) {
        let [all, inverse, last] = [0, 1, 2].map(|i| self.rooms[i].device);
        let (step, end, rows) = (self.step, cols.end, self.n - cols.end);
        self.update([at(last, end), at(all, cols.start * step + end), at(inverse, cols.start * BLOCK)], [step, step, BLOCK], rows, BLOCK, true);
        let side = |room: &Room, column| room.side(false, 8 * end, column, 8 * step);
        self.send(Copy2d { from: side(&self.rooms[2], 0), to: side(&self.rooms[0], cols.start), width: 8 * rows, height: BLOCK });
    }

    /// Queue what those take away from columns `cols`, from the diagonal down.
    fn subtract(&mut self, cols: Range<usize>) {
        let (step, last) = (self.step, at(self.rooms[2].device, cols.start));
        self.update([at(self.rooms[0].device, cols.start * step + cols.start), last, last], [step; 3], self.n - cols.start, cols.len(), false);
    }

    /// Queue the kernel of that name for so many rows and columns, with C, A and B and their steps.
    fn update(&mut self, [c, a, b]: [u64; 3], steps: [usize; 3], rows: usize, columns: usize, whole: bool) {
        let ([c_step, a_step, b_step], width, whole) = (steps.map(|s| s as u32), BLOCK as u32, u32::from(whole));
        let mut with: [*const c_void; 8] = [(&raw const c).cast(), (&raw const c_step).cast(), (&raw const a).cast(), (&raw const a_step).cast(), (&raw const b).cast(), (&raw const b_step).cast(), (&raw const width).cast(), (&raw const whole).cast()];
        self.launch(self.ready.update, [rows.div_ceil(TILE), columns.div_ceil(TILE)], [THREADS, THREADS], &mut with);
    }

    /// Queue `out` += `sign` M x, or M^T x with `up`; `out` is cleared before unless it is to `keep`.
    #[allow(clippy::too_many_arguments)]
    fn product(&mut self, up: bool, m: u64, step: usize, x: u64, out: u64, next: usize, rows: usize, keep: bool, sign: f32) {
        let (step, next, count, keep) = (step as u32, next as u32, rows as u32, u32::from(keep));
        let mut with: [*const c_void; 8] = [(&raw const m).cast(), (&raw const step).cast(), (&raw const x).cast(), (&raw const out).cast(), (&raw const next).cast(), (&raw const count).cast(), (&raw const keep).cast(), (&raw const sign).cast()];
        let (kernel, groups) = if up { (self.ready.up, BLOCK / FEW) } else { (self.ready.down, rows.div_ceil(ROWS)) };
        self.launch(kernel, [groups, 1], [ROWS, 1], &mut with);
    }

    fn launch(&mut self, kernel: Handle, groups: [usize; 2], threads: [usize; 2], with: &mut [*const c_void; 8]) {
        let [gx, gy, tx, ty] = [groups[0], groups[1], threads[0], threads[1]].map(|x| x as c_uint);
        // SAFETY: the arguments are of the types that all three kernels declare. Those work on whole
        // tiles or blocks, for which there is room.
        self.good &= unsafe { (self.cuda.driver.launch)(kernel, gx, gy, 1, tx, ty, 1, 0, self.stream, with.as_mut_ptr(), null_mut()) } == 0;
    }

    /// Something to wait for: all that is queued by now.
    fn mark(&mut self) -> Handle {
        let mut event = null_mut();
        // SAFETY: written before use.
        self.good &= unsafe { (self.cuda.driver.event)(&mut event, 0) == 0 && (self.cuda.driver.record)(event, self.stream) == 0 };
        event
    }

    fn wait(&mut self, event: Handle) {
        // SAFETY: made in `mark`, or null, which is refused.
        self.good &= unsafe { (self.cuda.driver.await_event)(event) == 0 && (self.cuda.driver.end_event)(event) == 0 };
    }
}

impl Factor for Job<'_> {
    fn substitute(&mut self, mut y: MatMut<'_, c32>, _par: Par) -> bool {
        let (n, step) = (self.n, self.step);
        // Whole blocks of rows and whole sets of vectors, filled up with zeros.
        let (next, count) = (n.next_multiple_of(BLOCK), y.ncols().next_multiple_of(SIDE));
        let bytes = next * count * 8;
        if self.cuda.ready().is_none() {
            return false;
        }
        let Some(room) = self.cuda.room(2 * bytes, true) else { return false };
        // SAFETY: that much was asked for, any bits make a number, and nobody else has it. The second
        // half is only used on the device.
        let host = unsafe { std::slice::from_raw_parts_mut(room.host.cast::<c32>(), next * count) };
        host.fill(c32::new(0.0, 0.0));
        for (to, from) in host.chunks_exact_mut(next).zip(y.as_ref().col_iter()) {
            to.iter_mut().zip(from.iter()).for_each(|(to, from)| *to = *from);
        }
        self.copy_bytes(true, &room, 0, bytes);
        let (l, inverse) = (self.rooms[0].device, self.rooms[1].device);
        for q in (0..count).step_by(SIDE) {
            let (one, two) = (at(room.device, q * next), at(room.device, next * count + q * next));
            // L two = one, then L^T one = two.
            for from in (0..n).step_by(BLOCK) {
                let end = from + BLOCK;
                self.product(false, at(inverse, from * BLOCK), BLOCK, at(one, from), at(two, from), next, BLOCK, false, 1.0);
                if end < n {
                    self.product(false, at(l, from * step + end), step, at(two, from), at(one, end), next, n - end, true, -1.0);
                }
            }
            for from in (0..n).step_by(BLOCK).rev() {
                let end = from + BLOCK;
                if end < n {
                    self.product(true, at(l, from * step + end), step, at(one, end), at(two, from), next, n - end, true, -1.0);
                }
                self.product(true, at(inverse, from * BLOCK), BLOCK, at(two, from), at(one, from), next, BLOCK, false, 1.0);
            }
        }
        self.copy_bytes(false, &room, 0, bytes);
        // SAFETY: made in `begin`.
        self.good &= unsafe { (self.cuda.driver.finish)(self.stream) } == 0;
        for (from, to) in host.chunks_exact(next).zip(y.as_mut().col_iter_mut()) {
            to.iter_mut().zip(from).for_each(|(to, from)| *to = *from);
        }
        self.cuda.keep(room);
        self.good
    }
}

impl Drop for Job<'_> {
    fn drop(&mut self) {
        // Rooms may go back only once the device is done with them.
        if !self.stream.is_null() && self.cuda.ready().is_some() {
            // SAFETY: made in `begin`.
            unsafe {
                (self.cuda.driver.finish)(self.stream);
                (self.cuda.driver.end_stream)(self.stream);
            }
        }
        self.rooms.drain(..).for_each(|r| self.cuda.keep(r));
    }
}
