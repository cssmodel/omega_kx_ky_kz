!=======================================================================
!  test_fft_mkl.f90
!
!  Verifies that the replacement dfftcc / fftcc reproduce the convention
!  of the original routines:
!
!        A(k) = sum_{j=0}^{n-1} a(j+1) * exp(+2*pi*i*j*k/n)     unscaled
!
!  It compares against a direct O(n^2) evaluation of that sum, at several
!  lengths including odd and prime n, so arbitrary-length support is
!  checked at the same time.
!
!  Build (with the MKL replacement):
!     ifort -O2 -I${MKLROOT}/include -o test_fft_mkl.e \
!           test_fft_mkl.f90 fft_mkl.f90 \
!           -L${MKLROOT}/lib/intel64 -lmkl_intel_lp64 -lmkl_sequential -lmkl_core
!
!  Build (against the original routines, to confirm they agree):
!     ifort -O2 -o test_fft_old.e test_fft_mkl.f90 dfftcc.f90 -fixed fftcc.f90
!
!  Every line should report PASS.
!=======================================================================
      program test_fft_mkl
      implicit none
      integer, parameter :: ntest = 7
      integer :: nlist(ntest) = (/ 2, 7, 8, 9, 13, 16, 60 /)
      integer :: it, n
      logical :: allpass

      allpass = .true.
      write(*,'(a)') '   n     max error (double)     max error (single)   result'
      write(*,'(a)') '  ---------------------------------------------------------'
      do it = 1, ntest
        n = nlist(it)
        call check(n, allpass)
      end do
      write(*,*)
      if (allpass) then
        write(*,'(a)') '  ALL TESTS PASSED'
      else
        write(*,'(a)') '  *** FAILURE -- convention or scaling does not match ***'
      end if
      end program test_fft_mkl

!-----------------------------------------------------------------------
      subroutine check(n, allpass)
      implicit none
      integer, intent(in)    :: n
      logical, intent(inout) :: allpass

      complex*16, allocatable :: ad(:), refd(:)
      complex,    allocatable :: as(:)
      integer,    allocatable :: iwk(:)
      real*8,     allocatable :: wk(:)
      real,       allocatable :: wks(:)

      real*8  :: pi, ang, errd, errs, scale
      integer :: j, k
      character(len=4) :: verdict

      allocate(ad(n), refd(n), as(n), iwk(6*n+150), wk(6*n+150), wks(6*n+150))
      pi = 4.0d0*atan(1.0d0)

!     a deterministic, non-trivial input
      do j = 1, n
        ad(j) = dcmplx(dble(j)*0.7d0 - 1.3d0, dble(mod(j*j,7)) - 3.0d0)
      end do
      as = cmplx(ad)

!     reference: direct sum with POSITIVE exponent, no normalisation
      do k = 1, n
        refd(k) = (0.0d0, 0.0d0)
        do j = 1, n
          ang = 2.0d0*pi*dble(j-1)*dble(k-1)/dble(n)
          refd(k) = refd(k) + ad(j)*dcmplx(cos(ang), sin(ang))
        end do
      end do

      call dfftcc(ad, n, iwk, wk)
      call  fftcc(as, n, iwk, wks)

      scale = 0.0d0
      do k = 1, n
        scale = max(scale, abs(refd(k)))
      end do
      if (scale == 0.0d0) scale = 1.0d0

      errd = 0.0d0
      errs = 0.0d0
      do k = 1, n
        errd = max(errd, abs(ad(k)      - refd(k))/scale)
        errs = max(errs, abs(dcmplx(as(k)) - refd(k))/scale)
      end do

      if (errd < 1.0d-12 .and. errs < 1.0d-5) then
        verdict = 'PASS'
      else
        verdict = 'FAIL'
        allpass = .false.
      end if
      write(*,'(i5,2x,e20.8,2x,e20.8,3x,a)') n, errd, errs, verdict

      deallocate(ad, refd, as, iwk, wk, wks)
      end subroutine check
