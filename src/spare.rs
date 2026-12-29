//! Memory of large matrices, kept from one frequency to the next. Pages that are fresh from the
//! system take longer to get than to fill.
use crate::solve::Field;
use faer::{MatMut, MatRef};
use std::marker::PhantomData;
use std::sync::Mutex;

#[derive(Default)]
pub struct Spare(Mutex<Vec<Vec<f64>>>);

/// A matrix in such memory, which goes back when it is dropped.
pub struct Block<'a, T: Field> {
    home: &'a Spare,
    room: Vec<f64>,
    rows: usize,
    columns: usize,
    step: usize,
    /// Never used, and thus zero.
    fresh: bool,
    kind: PhantomData<T>,
}

impl Spare {
    /// With any numbers in it. At most as much is kept as was ever in use at once.
    pub fn matrix<T: Field>(&self, rows: usize, columns: usize) -> Block<'_, T> {
        // Columns start on cache lines of their own, but not all at the same place in a page.
        let mut step = rows.next_multiple_of(16);
        if step.is_multiple_of(256) {
            step += 16;
        }
        let need = (step * columns * size_of::<T>()).div_ceil(size_of::<f64>());
        let mut all = self.0.lock().unwrap();
        let room = match all.iter().enumerate().filter(|(_, v)| v.len() >= need).min_by_key(|(_, v)| v.len()).map(|x| x.0) {
            Some(i) => Some(all.swap_remove(i)),
            None => {
                all.clear();
                None
            }
        };
        drop(all);
        let fresh = room.is_none();
        Block { home: self, room: room.unwrap_or_else(|| vec![0.0; need]), rows, columns, step, fresh, kind: PhantomData }
    }

    /// Give back what is not in use.
    pub fn clear(&self) {
        self.0.lock().unwrap().clear();
    }

    pub fn zeros<T: Field>(&self, rows: usize, columns: usize) -> Block<'_, T> {
        let mut b = self.matrix(rows, columns);
        if !b.fresh {
            crate::solve::par_columns(b.as_mut(), |_, c| c.fill(T::zero()));
        }
        b
    }
}

impl<T: Field> Block<'_, T> {
    pub fn as_ref(&self) -> MatRef<'_, T> {
        // SAFETY: `room` holds so many numbers, and any bits make a complex number. T needs no more
        // than the alignment of f64.
        const { assert!(align_of::<T>() <= align_of::<f64>()) };
        unsafe { MatRef::from_raw_parts(self.room.as_ptr().cast(), self.rows, self.columns, 1, self.step as isize) }
    }

    pub fn as_mut(&mut self) -> MatMut<'_, T> {
        // SAFETY: as above, and `self` is borrowed for as long.
        unsafe { MatMut::from_raw_parts_mut(self.room.as_mut_ptr().cast(), self.rows, self.columns, 1, self.step as isize) }
    }
}

impl<T: Field> Drop for Block<'_, T> {
    fn drop(&mut self) {
        self.home.0.lock().unwrap_or_else(|e| e.into_inner()).push(std::mem::take(&mut self.room));
    }
}
