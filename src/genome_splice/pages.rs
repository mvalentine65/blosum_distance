//! Large work buffers that are zero until written, without writing the zeros: fresh pages from the system.

/// A slice of `T`, all bits zero when new. Growing it drops what it held.
/// T must be plain numbers (all bits zero is a value, nothing to drop).
pub struct Pages<T: Copy> { at: *mut T, len: usize, bytes: usize, _t: std::marker::PhantomData<T> }

unsafe impl<T: Copy + Send> Send for Pages<T> {}

impl<T: Copy> Default for Pages<T> {
    fn default() -> Self { Pages { at: std::ptr::NonNull::dangling().as_ptr(), len: 0, bytes: 0, _t: std::marker::PhantomData } }
}

const PAGE: usize = 4096;

impl<T: Copy> Pages<T> {
    /// Room for n; what was there is lost when it has to grow. dense: every page will be written, so take large ones.
    pub fn grow(&mut self, n: usize, dense: bool) {
        if self.len >= n { return; }
        *self = Self::default(); // the old pages go first
        let bytes = (n * std::mem::size_of::<T>()).max(1 << 16).next_multiple_of(PAGE);
        #[cfg(target_os = "linux")]
        let at = unsafe {
            let p = libc::mmap(std::ptr::null_mut(), bytes, libc::PROT_READ | libc::PROT_WRITE, libc::MAP_PRIVATE | libc::MAP_ANONYMOUS | libc::MAP_NORESERVE, -1, 0);
            if p == libc::MAP_FAILED { std::alloc::handle_alloc_error(Self::layout(bytes)); }
            if dense && bytes >= 4 << 20 { libc::madvise(p, bytes, libc::MADV_HUGEPAGE); }
            p as *mut T
        };
        #[cfg(not(target_os = "linux"))]
        let at = unsafe {
            let _ = dense;
            let p = std::alloc::alloc_zeroed(Self::layout(bytes));
            if p.is_null() { std::alloc::handle_alloc_error(Self::layout(bytes)); }
            p as *mut T
        };
        *self = Pages { at, len: bytes / std::mem::size_of::<T>(), bytes, _t: std::marker::PhantomData };
    }
    pub fn bytes(&self) -> usize { self.bytes }
    fn layout(bytes: usize) -> std::alloc::Layout { std::alloc::Layout::from_size_align(bytes, PAGE).unwrap() }
}

impl<T: Copy> Drop for Pages<T> {
    fn drop(&mut self) {
        if self.bytes == 0 { return; }
        #[cfg(target_os = "linux")]
        unsafe { libc::munmap(self.at as *mut libc::c_void, self.bytes); }
        #[cfg(not(target_os = "linux"))]
        unsafe { std::alloc::dealloc(self.at as *mut u8, Self::layout(self.bytes)); }
    }
}

impl<T: Copy> std::ops::Deref for Pages<T> {
    type Target = [T];
    #[inline(always)]
    fn deref(&self) -> &[T] { unsafe { std::slice::from_raw_parts(self.at, self.len) } }
}
impl<T: Copy> std::ops::DerefMut for Pages<T> {
    #[inline(always)]
    fn deref_mut(&mut self) -> &mut [T] { unsafe { std::slice::from_raw_parts_mut(self.at, self.len) } }
}