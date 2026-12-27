//! Large blocks of memory straight from the system and straight back, on macOS. Its allocator keeps freed
//! ones for later; as each mesh asks for other sizes they added up to 1 GB after solves of 0.5 GB,
//! beyond what YAEMS_MEMORY allows. Linux and Windows do this by themselves.
use std::alloc::{GlobalAlloc, Layout, System};
use std::ffi::c_void;

/// From here on the time for fresh pages is small next to what is done with them.
const LARGE: usize = 16_000_000;

struct Pages;

#[global_allocator]
static PAGES: Pages = Pages;

unsafe extern "C" {
    fn mmap(at: *mut c_void, len: usize, protection: i32, flags: i32, file: i32, offset: i64) -> *mut c_void;
    fn munmap(at: *mut c_void, len: usize) -> i32;
}

/// Pages start at multiples of 4096 at least.
fn large(l: Layout) -> bool {
    l.size() >= LARGE && l.align() <= 4096
}

// SAFETY: a block goes back the way it came, as that follows from its layout alone, and `realloc` copies
// wherever either block is a large one.
unsafe impl GlobalAlloc for Pages {
    unsafe fn alloc(&self, l: Layout) -> *mut u8 {
        if !large(l) {
            return unsafe { System.alloc(l) };
        }
        // Read and write; private and anonymous.
        let p = unsafe { mmap(std::ptr::null_mut(), l.size(), 1 | 2, 0x0002 | 0x1000, -1, 0) };
        if p as isize == -1 { std::ptr::null_mut() } else { p.cast() }
    }

    unsafe fn alloc_zeroed(&self, l: Layout) -> *mut u8 {
        // Fresh pages are zero.
        if large(l) { unsafe { self.alloc(l) } } else { unsafe { System.alloc_zeroed(l) } }
    }

    unsafe fn dealloc(&self, p: *mut u8, l: Layout) {
        if large(l) {
            unsafe { munmap(p.cast(), l.size()) };
        } else {
            unsafe { System.dealloc(p, l) }
        }
    }

    unsafe fn realloc(&self, p: *mut u8, l: Layout, size: usize) -> *mut u8 {
        // SAFETY: the caller keeps `size` within what a layout may have.
        let new = unsafe { Layout::from_size_align_unchecked(size, l.align()) };
        if !large(l) && !large(new) {
            return unsafe { System.realloc(p, l, size) };
        }
        let q = unsafe { self.alloc(new) };
        if !q.is_null() {
            unsafe {
                std::ptr::copy_nonoverlapping(p, q, l.size().min(size));
                self.dealloc(p, l);
            }
        }
        q
    }
}

#[cfg(test)]
mod tests {
    /// Blocks that grow and shrink across the limit keep what is in them, and zeroed ones are zero.
    #[test]
    fn blocks_keep_their_contents() {
        for n in [super::LARGE - 1, super::LARGE, super::LARGE + 5000] {
            let mut v: Vec<u8> = (0..1000).map(|i| i as u8).collect();
            v.reserve_exact(n);
            v.resize(n, 7);
            v.reserve_exact(2 * n);
            v.truncate(1000);
            v.shrink_to_fit();
            assert!(v.iter().enumerate().all(|(i, x)| *x == i as u8));
            assert!(vec![0u8; n].iter().all(|x| *x == 0));
        }
    }
}
