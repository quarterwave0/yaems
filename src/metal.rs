//! Apple GPUs through Metal Performance Shaders, called through the Objective-C runtime so that
//! nothing needs to be linked or compiled. The frameworks are loaded when first needed.
//!
//! The matrix product there takes real numbers only. An update C -= A B^T of interleaved complex
//! numbers is one of real matrices: with rows of C^T as (re, im) pairs, C^T -= B' A', where B' has
//! (re, im) of B side by side and A' has two rows for each column of A, (re, im) and (-im, re).
use crate::gpu::{Device, Factor};
use crate::product::Scaled;
use faer::reborrow::IntoConst;
use faer::{MatMut, Par, c32};
use rayon::prelude::*;
use std::collections::VecDeque;
use std::ffi::{CStr, c_char, c_int, c_void};
use std::ops::Range;
use std::sync::Mutex;

type Id = *mut c_void;
type Sel = *const c_void;

#[link(name = "objc")]
unsafe extern "C" {
    fn objc_msgSend();
    fn sel_registerName(name: *const c_char) -> Sel;
    fn objc_getClass(name: *const c_char) -> Id;
    fn objc_autoreleasePoolPush() -> Id;
    fn objc_autoreleasePoolPop(pool: Id);
}
unsafe extern "C" {
    fn dlopen(path: *const c_char, mode: c_int) -> Id;
    fn dlsym(handle: Id, name: *const c_char) -> Id;
}

/// Send a message: `send!(object, c"name:with:", (Type) value, ... => Result)`.
macro_rules! send {
    ($o:expr, $s:literal $(, ($t:ty) $v:expr)* => $r:ty) => {{
        let f: unsafe extern "C" fn(Id, Sel $(, $t)*) -> $r = std::mem::transmute(objc_msgSend as *const c_void);
        f($o, sel_registerName($s.as_ptr()) $(, $v)*)
    }};
}

/// Drops what the calls inside leave to be released later.
fn pooled<T>(f: impl FnOnce() -> T) -> T {
    // SAFETY: push and pop are paired on this thread.
    unsafe {
        let pool = objc_autoreleasePoolPush();
        let r = f();
        objc_autoreleasePoolPop(pool);
        r
    }
}

/// A strong reference.
struct Object(Id);
// SAFETY: devices, queues, buffers and committed command buffers may be used from any thread.
unsafe impl Send for Object {}
unsafe impl Sync for Object {}
impl Object {
    /// From a call that hands over ownership (new, alloc, init).
    fn owned(id: Id) -> Option<Self> {
        (!id.is_null()).then_some(Self(id))
    }
    /// From any other call.
    fn kept(id: Id) -> Option<Self> {
        // SAFETY: a live object or null, which is ignored.
        unsafe { send!(id, c"retain" => Id) };
        Self::owned(id)
    }
}
impl Drop for Object {
    fn drop(&mut self) {
        // SAFETY: this reference is ours.
        unsafe { send!(self.0, c"release" => ()) }
    }
}

struct Buffer {
    at: *mut c_void,
    bytes: usize,
    id: Object,
}
// SAFETY: plain memory, handed out through &mut only.
unsafe impl Send for Buffer {}
unsafe impl Sync for Buffer {}

struct Metal {
    device: Object,
    queue: Object,
    /// Buffers to use again, as fresh memory costs time to clear.
    spare: Mutex<Vec<Buffer>>,
}

pub fn open() -> Option<Box<dyn Device>> {
    // SAFETY: the signatures are those of the system headers.
    pooled(|| unsafe {
        for lib in [c"/System/Library/Frameworks/CoreGraphics.framework/CoreGraphics", c"/System/Library/Frameworks/MetalPerformanceShaders.framework/MetalPerformanceShaders"] {
            if dlopen(lib.as_ptr(), 2).is_null() {
                return None;
            }
        }
        let metal = dlopen(c"/System/Library/Frameworks/Metal.framework/Metal".as_ptr(), 2);
        let find = |lib: Id, name: &CStr| Some(dlsym(lib, name.as_ptr())).filter(|p| !p.is_null());
        let mps = dlopen(c"/System/Library/Frameworks/MetalPerformanceShaders.framework/MetalPerformanceShaders".as_ptr(), 2);
        let make: unsafe extern "C" fn() -> Id = std::mem::transmute(find(metal, c"MTLCreateSystemDefaultDevice")?);
        let good: unsafe extern "C" fn(Id) -> bool = std::mem::transmute(find(mps, c"MPSSupportsMTLDevice")?);
        let device = Object::owned(make())?;
        if !good(device.0) || !send!(device.0, c"hasUnifiedMemory" => bool) {
            return None;
        }
        let queue = Object::owned(send!(device.0, c"newCommandQueue" => Id))?;
        Some(Box::new(Metal { device, queue, spare: Mutex::default() }) as Box<dyn Device>)
    })
}

impl Metal {
    fn buffer(&self, bytes: usize) -> Option<Buffer> {
        let mut spare = self.spare.lock().unwrap();
        // One that fits without wasting more than half.
        if let Some(i) = (0..spare.len()).filter(|i| (bytes..=2 * bytes).contains(&spare[*i].bytes)).min_by_key(|i| spare[*i].bytes) {
            return Some(spare.swap_remove(i));
        }
        spare.clear();
        drop(spare);
        // SAFETY: option 0 is memory shared with the processor.
        unsafe {
            if bytes > send!(self.device.0, c"maxBufferLength" => usize) {
                return None;
            }
            let id = Object::owned(send!(self.device.0, c"newBufferWithLength:options:", (usize) bytes, (usize) 0 => Id))?;
            Some(Buffer { at: send!(id.0, c"contents" => Id), bytes, id })
        }
    }
}

impl Metal {
    /// Room for an n x n matrix to be factored in panels of `width`. None if there is not enough.
    fn begin(&self, n: usize, width: usize) -> Option<Job<'_>> {
        // Columns start on cache lines of their own, so that both sides can work next to each other.
        let step = n.next_multiple_of(16);
        let mut need = vec![step * n * 8];
        // Two panels, each as B' and as A', which is twice as large.
        for _ in 0..2 {
            need.extend([n * width * 8, 2 * step * width * 8]);
        }
        let mut b: Vec<Buffer> = need.into_iter().map(|b| self.buffer(b)).collect::<Option<_>>()?;
        let panels = b.split_off(1);
        Some(Job { metal: self, n, step, matrix: b.pop(), panels, turn: 0, panel: 0..0, open: None, sent: VecDeque::new(), good: true })
    }
}

impl Device for Metal {
    fn suits(&self, unknowns: usize) -> bool {
        unknowns >= 1800
    }

    fn rest(&self) {
        self.spare.lock().unwrap().clear();
    }

    /// The processor does the narrow panels, the device the products, which are nearly all of the work.
    fn factor<'a>(&'a self, a: &Scaled, par: Par) -> Option<Box<dyn Factor + 'a>> {
        let n = a.d.len();
        let width = if n < 6000 { 256 } else { 512 };
        let mut w = self.begin(n, width)?;
        crate::solve::par_columns(w.host(), |j, col| {
            for (x, z) in col[j..].iter_mut().zip(a.below(j)) {
                *x = c32::new(z.re as f32, z.im as f32);
            }
        });
        let mut at = 0;
        while at < n {
            let end = (at + width).min(n);
            {
                let all = w.host();
                crate::solve::panel(all.submatrix_mut(at, at, n - at, end - at), par);
            }
            if end < n {
                w.panel(at..end);
                // The next panel first, so that work on it can go on beside the rest.
                let next = (end + width).min(n);
                w.update(end..next);
                w.submit();
                // Strips waste some work above the diagonal, but too many of them are slow.
                let strip = ((n - next) / 10).max(width).next_multiple_of(64);
                let mut from = next;
                while from < n {
                    let to = if n - from < 2 * strip { n } else { from + strip };
                    w.update(from..to);
                    from = to;
                }
                // Nothing is left to go on beside once the next panel is the last.
                if next < n {
                    w.submit();
                }
                if !w.wait(usize::from(next < n)) {
                    return None;
                }
            }
            at = end;
        }
        w.wait(0).then(|| Box::new(w) as Box<dyn Factor>)
    }
}

struct Job<'a> {
    metal: &'a Metal,
    n: usize,
    /// Elements from one column to the next.
    step: usize,
    /// Always there until dropped.
    matrix: Option<Buffer>,
    panels: Vec<Buffer>,
    turn: usize,
    panel: Range<usize>,
    open: Option<Object>,
    sent: VecDeque<Object>,
    good: bool,
}

const FLOAT32: u32 = 0x1000_0000 | 32;

/// A view of part of a buffer as a real matrix, stored by rows; `at` and `step` count bytes.
unsafe fn view(b: &Buffer, at: usize, rows: usize, columns: usize, step: usize) -> Option<Object> {
    assert!(rows > 0 && columns > 0 && step >= 4 * columns && at + (rows - 1) * step + 4 * columns <= b.bytes);
    // SAFETY: inside the buffer, as just checked.
    unsafe {
        let d = send!(objc_getClass(c"MPSMatrixDescriptor".as_ptr()), c"matrixDescriptorWithRows:columns:rowBytes:dataType:", (usize) rows, (usize) columns, (usize) step, (u32) FLOAT32 => Id);
        let m = send!(objc_getClass(c"MPSMatrix".as_ptr()), c"alloc" => Id);
        Object::owned(send!(m, c"initWithBuffer:offset:descriptor:", (Id) b.id.0, (usize) at, (Id) d => Id))
    }
}

impl Job<'_> {
    /// The matrix. Columns with a pending update must be left alone until waited for.
    fn host(&mut self) -> MatMut<'_, c32> {
        // SAFETY: the buffer holds n columns of `step`, zeroed or written before. `factor`
        // stays out of columns that the device is at work on.
        unsafe { MatMut::from_raw_parts_mut(self.matrix.as_ref().unwrap().at.cast::<c32>(), self.n, self.n, 1, self.step as isize) }
    }

    /// Take over a finished panel: columns `panel` below row `panel.end`. At most two are in use.
    fn panel(&mut self, panel: Range<usize>) {
        self.turn ^= 1;
        self.panel = panel.clone();
        let (rows, k, step) = (self.n - panel.end, panel.len(), self.step);
        let [b, a] = &self.panels[2 * self.turn..2 * self.turn + 2] else { unreachable!() };
        assert!(b.bytes >= rows * k * 8 && a.bytes >= 2 * rows * k * 8);
        // SAFETY: sizes are checked above, `wait` has seen to it that the device is done with this
        // pair, and the panel itself is only read by anyone.
        let (from, b, a) = unsafe {
            let all = self.matrix.as_ref().unwrap().at.cast::<c32>().add(panel.start * step);
            (std::slice::from_raw_parts(all, k * step), std::slice::from_raw_parts_mut(b.at.cast::<c32>(), rows * k), std::slice::from_raw_parts_mut(a.at.cast::<c32>(), 2 * rows * k))
        };
        let col = |j: usize| &from[j * step + panel.end..j * step + panel.end + rows];
        b.par_chunks_mut(32 * k).enumerate().for_each(|(c, out)| {
            for j in 0..k {
                for (row, z) in out.chunks_exact_mut(k).zip(&col(j)[32 * c..]) {
                    row[j] = *z;
                }
            }
        });
        a.par_chunks_mut(2 * rows).enumerate().for_each(|(j, out)| {
            let (one, two) = out.split_at_mut(rows);
            one.copy_from_slice(col(j));
            for (t, z) in two.iter_mut().zip(col(j)) {
                *t = c32::new(-z.im, z.re);
            }
        });
    }

    /// Queue A -= P P^T (no conjugation) for the last panel P, in columns `cols` from row
    /// `cols.start` down. Queued work is done in order.
    fn update(&mut self, cols: Range<usize>) {
        let (skip, k) = (cols.start - self.panel.end, self.panel.len());
        let (rows, all) = (self.n - cols.start, self.n - self.panel.end);
        let [b, a] = &self.panels[2 * self.turn..2 * self.turn + 2] else { unreachable!() };
        // SAFETY: signatures as in MPSMatrixMultiplication.h; the views check their bounds.
        let done = pooled(|| unsafe {
            if self.open.is_none() {
                self.open = Object::kept(send!(self.metal.queue.0, c"commandBuffer" => Id));
            }
            let open = self.open.as_ref()?;
            let left = view(b, skip * k * 8, cols.len(), 2 * k, k * 8)?;
            let right = view(a, skip * 8, 2 * k, 2 * rows, all * 8)?;
            let out = view(self.matrix.as_ref()?, (cols.start * self.step + cols.start) * 8, cols.len(), 2 * rows, self.step * 8)?;
            let m = send!(objc_getClass(c"MPSMatrixMultiplication".as_ptr()), c"alloc" => Id);
            let m = Object::owned(send!(m, c"initWithDevice:transposeLeft:transposeRight:resultRows:resultColumns:interiorColumns:alpha:beta:",
                (Id) self.metal.device.0, (bool) false, (bool) false, (usize) cols.len(), (usize) 2 * rows, (usize) 2 * k, (f64) -1.0, (f64) 1.0 => Id))?;
            send!(m.0, c"encodeToCommandBuffer:leftMatrix:rightMatrix:resultMatrix:", (Id) open.0, (Id) left.0, (Id) right.0, (Id) out.0 => ());
            Some(())
        });
        self.good &= done.is_some();
    }

    /// Start what is queued.
    fn submit(&mut self) {
        if let Some(b) = self.open.take() {
            // SAFETY: committed once.
            unsafe { send!(b.0, c"commit" => ()) };
            self.sent.push_back(b);
        }
    }

    /// Wait for everything that was submitted before the last `but` submissions. False if it failed.
    fn wait(&mut self, but: usize) -> bool {
        while self.sent.len() > but {
            let b = self.sent.pop_front().unwrap();
            // SAFETY: committed before. Status 4 is completed, 5 is error.
            self.good &= pooled(|| unsafe {
                send!(b.0, c"waitUntilCompleted" => ());
                send!(b.0, c"status" => usize) == 4
            });
        }
        self.good
    }
}

impl Factor for Job<'_> {
    fn substitute(&mut self, y: MatMut<'_, c32>, par: Par) -> bool {
        <c32 as crate::solve::Field>::substitute(self.host().into_const(), y, par);
        true
    }
}

impl Drop for Job<'_> {
    fn drop(&mut self) {
        self.open = None;
        self.wait(0);
        let mut spare = self.metal.spare.lock().unwrap();
        spare.extend(self.matrix.take());
        spare.append(&mut self.panels);
        // Enough for two at once; the largest go first.
        while spare.len() > 10 {
            let i = (0..spare.len()).max_by_key(|i| spare[*i].bytes).unwrap();
            spare.swap_remove(i);
        }
    }
}
