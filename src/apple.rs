//! The matrix unit of Apple processors, by way of the Accelerate framework. One thread there does
//! more than all others together. Found when first needed, so nothing is linked.
use faer::{Mat, MatMut, MatRef, c32, c64};
use std::ffi::{CStr, c_char, c_int, c_void};
use std::sync::OnceLock;

unsafe extern "C" {
    fn dlopen(path: *const c_char, mode: c_int) -> *mut c_void;
    fn dlsym(handle: *mut c_void, name: *const c_char) -> *mut c_void;
}

type Gemm = unsafe extern "C" fn(c_int, c_int, c_int, c_int, c_int, c_int, *const c32, *const c32, c_int, *const c32, c_int, *const c32, *mut c32, c_int);
type Gemm64 = unsafe extern "C" fn(c_int, c_int, c_int, c_int, c_int, c_int, *const c64, *const c64, c_int, *const c64, c_int, *const c64, *mut c64, c_int);
type Syrk = unsafe extern "C" fn(c_int, c_int, c_int, c_int, c_int, *const c32, *const c32, c_int, *const c32, *mut c32, c_int);
type Threading = unsafe extern "C" fn(u32) -> c_int;

pub struct Blas {
    gemm: Gemm,
    gemm64: Gemm64,
    syrk: Syrk,
    threading: Threading,
}

/// None before macOS 15, which cannot be told to use one thread.
pub fn blas() -> Option<&'static Blas> {
    static BLAS: OnceLock<Option<Blas>> = OnceLock::new();
    BLAS.get_or_init(|| {
        // SAFETY: names and signatures are those of cblas.h and thread_api.h.
        unsafe {
            let lib = dlopen(c"/System/Library/Frameworks/Accelerate.framework/Accelerate".as_ptr(), 2);
            if lib.is_null() {
                return None;
            }
            let find = |name: &CStr| Some(dlsym(lib, name.as_ptr())).filter(|p| !p.is_null());
            Some(Blas {
                gemm: std::mem::transmute::<*mut c_void, Gemm>(find(c"cblas_cgemm$NEWLAPACK")?),
                gemm64: std::mem::transmute::<*mut c_void, Gemm64>(find(c"cblas_zgemm$NEWLAPACK")?),
                syrk: std::mem::transmute::<*mut c_void, Syrk>(find(c"cblas_csyrk$NEWLAPACK")?),
                threading: std::mem::transmute::<*mut c_void, Threading>(find(c"BLASSetThreading")?),
            })
        }
    }).as_ref()
}

const BY_COLUMNS: c_int = 102;
const PLAIN: c_int = 111;
const TRANSPOSED: c_int = 112;
const LOWER: c_int = 122;
const ZERO: c32 = c32::new(0.0, 0.0);
const ONE: c32 = c32::new(1.0, 0.0);
const MINUS: c32 = c32::new(-1.0, 0.0);

/// Columns that are finished before the rest hears of them.
const WIDTH: usize = 256;
/// Blocks on the diagonal that are factored and inverted number by number.
const LEAF: usize = 32;

impl Blas {
    /// A x.
    pub fn times(&self, a: MatRef<'_, c64>, x: &Mat<c64>, many: bool) -> Mat<c64> {
        let mut y = Mat::<c64>::zeros(a.nrows(), x.ncols());
        assert!(a.ncols() == x.nrows() && a.row_stride() == 1);
        // SAFETY: as in `factor`; all three have the sizes given.
        unsafe {
            (self.threading)(u32::from(!many));
            (self.gemm64)(BY_COLUMNS, PLAIN, PLAIN, a.nrows() as c_int, x.ncols() as c_int, a.ncols() as c_int, &c64::ONE, a.as_ptr(), a.col_stride() as c_int, x.as_ptr(), x.col_stride() as c_int, &c64::ZERO, y.as_ptr_mut(), y.col_stride() as c_int);
        }
        y
    }

    /// A x for a symmetric A, of which only blocks from the diagonal down are read, each once for
    /// itself and for what mirrors it.
    pub fn mirrored(&self, a: MatRef<'_, c64>, x: &Mat<c64>, threads: usize) -> Mat<c64> {
        use rayon::prelude::*;
        const SIDE: usize = 256;
        let (n, p) = (a.nrows(), x.ncols());
        assert!(a.ncols() == n && x.nrows() == n && a.row_stride() == 1);
        let blocks = n.div_ceil(SIDE);
        let all: Vec<(usize, usize)> = (0..blocks).flat_map(|j| (j..blocks).map(move |i| (i * SIDE, j * SIDE))).collect();
        let next = std::sync::atomic::AtomicUsize::new(0);
        (0..threads).into_par_iter().map(|_| {
            let mut y = Mat::<c64>::zeros(n, p);
            // SAFETY: as in `factor`.
            unsafe { (self.threading)(1) };
            while let Some((r, c)) = all.get(next.fetch_add(1, std::sync::atomic::Ordering::Relaxed)) {
                let (h, w) = (SIDE.min(n - r), SIDE.min(n - c));
                let mut add = |kind: c_int, rows: usize, columns: usize, from: usize, to: usize| {
                    // SAFETY: the block and the rows of x and y that belong to it are all inside.
                    unsafe { (self.gemm64)(BY_COLUMNS, kind, PLAIN, rows as c_int, p as c_int, columns as c_int, &c64::ONE, a.submatrix(*r, *c, h, w).as_ptr(), a.col_stride() as c_int, x.as_ptr().add(from), x.col_stride() as c_int, &c64::ONE, y.as_ptr_mut().add(to), y.col_stride() as c_int) };
                };
                add(PLAIN, h, w, *c, *r);
                if r != c {
                    add(TRANSPOSED, w, h, *r, *c);
                }
            }
            y
        }).reduce_with(|a, b| a + b).expect("at least one thread")
    }

    /// A = L L^T in the lower triangle. `many`: on as many threads as the system likes, which are few.
    pub fn factor(&self, mut a: MatMut<'_, c32>, many: bool) {
        // SAFETY: 0 is for many threads, 1 for a single one, in calls from this thread.
        unsafe { (self.threading)(u32::from(!many)) };
        let n = a.nrows();
        let mut room = vec![ZERO; n * LEAF];
        let mut at = 0;
        while at < n {
            let end = (at + WIDTH).min(n);
            self.panel(a.as_mut().submatrix_mut(at, at, n - at, end - at), &mut room);
            let (_, _, low, rest) = a.as_mut().split_at_mut(end, end);
            if end < n {
                let p = low.subcols(at, end - at);
                assert!(p.row_stride() == 1 && rest.row_stride() == 1);
                // SAFETY: `p` has as many rows as `rest`, which is square, and they do not overlap.
                unsafe { (self.syrk)(BY_COLUMNS, LOWER, PLAIN, (n - end) as c_int, (end - at) as c_int, &MINUS, p.as_ptr(), p.col_stride() as c_int, &ONE, rest.as_ptr_mut(), rest.col_stride() as c_int) };
            }
            at = end;
        }
    }

    /// The first columns of that alone.
    pub fn columns(&self, a: MatMut<'_, c32>, many: bool) {
        // SAFETY: as above.
        unsafe { (self.threading)(u32::from(!many)) };
        let mut room = vec![ZERO; a.nrows() * LEAF];
        self.panel(a, &mut room);
    }

    /// L^-T L^-1 y in place of `y`, for L in the lower triangle. What takes time is reading L, for
    /// which one thread is enough.
    pub fn substitute(&self, l: MatRef<'_, c32>, mut y: MatMut<'_, c32>) {
        // SAFETY: as above.
        unsafe { (self.threading)(1) };
        let n = l.nrows();
        assert!(l.ncols() == n && y.nrows() == n && l.row_stride() == 1 && y.row_stride() == 1 && l.col_stride() >= n as isize && y.col_stride() >= n as isize);
        self.forward(l, y.as_mut());
        self.back(l, y);
    }

    fn split(n: usize) -> usize {
        if n > WIDTH { WIDTH } else { (n / 2).next_multiple_of(LEAF) }
    }

    fn forward(&self, mut l: MatRef<'_, c32>, mut y: MatMut<'_, c32>) {
        while l.nrows() > LEAF {
            let n = l.nrows();
            let at = Self::split(n);
            let (one, _, low, rest) = l.split_at(at, at);
            let (mut top, below) = y.split_at_row_mut(at);
            self.forward(one, top.as_mut());
            // SAFETY: `low` has the rows of `below` and as many columns as `top` has rows.
            unsafe { (self.gemm)(BY_COLUMNS, PLAIN, PLAIN, (n - at) as c_int, top.ncols() as c_int, at as c_int, &MINUS, low.as_ptr(), low.col_stride() as c_int, top.as_ptr(), top.col_stride() as c_int, &ONE, below.as_ptr_mut(), below.col_stride() as c_int) };
            (l, y) = (rest, below);
        }
        for c in 0..y.ncols() {
            for j in 0..l.nrows() {
                let x = y[(j, c)] / l[(j, j)];
                y[(j, c)] = x;
                for i in j + 1..l.nrows() {
                    y[(i, c)] -= l[(i, j)] * x;
                }
            }
        }
    }

    fn back(&self, l: MatRef<'_, c32>, mut y: MatMut<'_, c32>) {
        let n = l.nrows();
        if n > LEAF {
            // From the last block up, each after all below it.
            let step = Self::split(n);
            for at in (0..n).step_by(step).rev() {
                let end = (at + step).min(n);
                let (top, below) = y.as_mut().subrows_mut(at, n - at).split_at_row_mut(end - at);
                if end < n {
                    let low = l.submatrix(end, at, n - end, end - at);
                    // SAFETY: as above, with the columns of `low` as rows.
                    unsafe { (self.gemm)(BY_COLUMNS, TRANSPOSED, PLAIN, (end - at) as c_int, top.ncols() as c_int, (n - end) as c_int, &MINUS, low.as_ptr(), low.col_stride() as c_int, below.as_ptr(), below.col_stride() as c_int, &ONE, top.as_ptr_mut(), top.col_stride() as c_int) };
                }
                self.back(l.submatrix(at, at, end - at, end - at), top);
            }
            return;
        }
        for c in 0..y.ncols() {
            for j in (0..n).rev() {
                let sum = (j + 1..n).fold(y[(j, c)], |s, i| s - l[(i, j)] * y[(i, c)]);
                y[(j, c)] = sum / l[(j, j)];
            }
        }
    }

    /// The same for the first columns: L of the square at the top, and what it leaves below. Products
    /// with inverses, as solving with triangles is slow on this unit. What that costs in accuracy the
    /// corrections make up for. `room` holds a leaf's columns.
    fn panel(&self, mut a: MatMut<'_, c32>, room: &mut [c32]) {
        let (m, n) = (a.nrows(), a.ncols());
        assert!(m >= n && a.row_stride() == 1 && a.col_stride() >= m as isize && room.len() >= (m - n.min(LEAF)) * n.min(LEAF));
        let step = a.col_stride() as c_int;
        if n > LEAF {
            let half = (n / 2).next_multiple_of(LEAF);
            self.panel(a.as_mut().subcols_mut(0, half), room);
            let (left, right) = a.as_mut().split_at_col_mut(half);
            let (left, right) = (left.subrows(half, m - half), right.subrows_mut(half, m - half));
            // SAFETY: rows from `half` down of both, the first `n - half` of them on the right.
            unsafe { (self.gemm)(BY_COLUMNS, PLAIN, TRANSPOSED, (m - half) as c_int, (n - half) as c_int, half as c_int, &MINUS, left.as_ptr(), step, left.as_ptr(), step, &ONE, right.as_ptr_mut(), step) };
            return self.panel(right, room);
        }
        let (mut top, low) = a.split_at_row_mut(n);
        crate::factor::factor(top.as_mut(), faer::Par::Seq);
        let rows = m - n;
        if rows == 0 {
            return;
        }
        // L^-T, column by column of L^-1.
        let mut w = [ZERO; LEAF * LEAF];
        for c in 0..n {
            for r in c..n {
                let sum = (c..r).fold(if r == c { ONE } else { ZERO }, |s, k| s - top[(r, k)] * w[c + k * n]);
                w[c + r * n] = sum / top[(r, r)];
            }
        }
        for (j, to) in room.chunks_exact_mut(rows).take(n).enumerate() {
            to.copy_from_slice(low.as_ref().col(j).try_as_col_major().unwrap().as_slice());
        }
        // SAFETY: `room` holds `rows` x n and `w` n x n numbers, as `low` does with its own step.
        unsafe { (self.gemm)(BY_COLUMNS, PLAIN, PLAIN, rows as c_int, n as c_int, n as c_int, &ONE, room.as_ptr(), rows as c_int, w.as_ptr(), n as c_int, &ZERO, low.as_ptr_mut(), step) };
    }
}
