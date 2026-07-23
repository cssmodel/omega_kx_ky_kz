!=======================================================================
!  fft_mkl.f90
!
!  Drop-in replacements for the legacy routines  dfftcc  and  fftcc,
!  implemented on Intel MKL's DFTI interface.
!
!  The call signatures are unchanged, so no calling code needs editing:
!
!        call dfftcc(a, n, iwk, wk)      a : complex*16(n), in place
!        call  fftcc(a, n, iwk, wk)      a : complex(n),    in place
!
!  The arguments iwk and wk are accepted and ignored; they exist only so
!  that existing call sites compile unmodified.
!
!  CONVENTION -- verified numerically against the original routines:
!
!        A(k)  <-  sum_{j=0}^{n-1}  a(j+1) * exp( +2*pi*i*j*k/n )
!
!  i.e. POSITIVE exponent and NO 1/n normalisation.  In MKL terms this is
!  DftiComputeBackward with the default DFTI_BACKWARD_SCALE = 1.0.
!  (numpy equivalent:  np.fft.ifft(a) * n)
!
!  Arbitrary n is supported, odd, even, or prime.
!
!  The descriptor is cached and rebuilt only when n changes, so repeated
!  calls at the same length -- the common case in the transform loops --
!  do not pay the setup cost.  The routines are NOT thread safe; the
!  current code calls them serially.
!
!  Build:  add  -I${MKLROOT}/include  and link MKL as before.
!=======================================================================

      module fft_mkl_cache
        use MKL_DFTI
        implicit none
        type(DFTI_DESCRIPTOR), pointer, save :: hd => null()
        type(DFTI_DESCRIPTOR), pointer, save :: hs => null()
        integer, save :: nd_cached = -1
        integer, save :: ns_cached = -1
      end module fft_mkl_cache

!-----------------------------------------------------------------------
!  double precision  --  replaces dfftcc
!-----------------------------------------------------------------------
      subroutine dfftcc(a, n, iwk, wk)
        use MKL_DFTI
        use fft_mkl_cache
        implicit none
        integer,    intent(in)    :: n
        integer,    intent(inout) :: iwk(*)
        real*8,     intent(inout) :: wk(*)
        complex*16, intent(inout) :: a(n)
        integer :: status

        if (n <= 0) return
        if (n == 1) return

        if (nd_cached /= n) then
          if (associated(hd)) status = DftiFreeDescriptor(hd)
          status = DftiCreateDescriptor(hd, DFTI_DOUBLE, DFTI_COMPLEX, 1, n)
          if (status /= 0) then
            write(*,*) 'dfftcc: DftiCreateDescriptor failed, n =', n
            stop
          end if
          status = DftiCommitDescriptor(hd)
          if (status /= 0) then
            write(*,*) 'dfftcc: DftiCommitDescriptor failed, n =', n
            stop
          end if
          nd_cached = n
        end if

        status = DftiComputeBackward(hd, a)
        if (status /= 0) then
          write(*,*) 'dfftcc: DftiComputeBackward failed, n =', n
          stop
        end if
      end subroutine dfftcc

!-----------------------------------------------------------------------
!  single precision  --  replaces fftcc
!-----------------------------------------------------------------------
      subroutine fftcc(a, n, iwk, wk)
        use MKL_DFTI
        use fft_mkl_cache
        implicit none
        integer, intent(in)    :: n
        integer, intent(inout) :: iwk(*)
        real,    intent(inout) :: wk(*)
        complex, intent(inout) :: a(n)
        integer :: status

        if (n <= 0) return
        if (n == 1) return

        if (ns_cached /= n) then
          if (associated(hs)) status = DftiFreeDescriptor(hs)
          status = DftiCreateDescriptor(hs, DFTI_SINGLE, DFTI_COMPLEX, 1, n)
          if (status /= 0) then
            write(*,*) 'fftcc: DftiCreateDescriptor failed, n =', n
            stop
          end if
          status = DftiCommitDescriptor(hs)
          if (status /= 0) then
            write(*,*) 'fftcc: DftiCommitDescriptor failed, n =', n
            stop
          end if
          ns_cached = n
        end if

        status = DftiComputeBackward(hs, a)
        if (status /= 0) then
          write(*,*) 'fftcc: DftiComputeBackward failed, n =', n
          stop
        end if
      end subroutine fftcc
