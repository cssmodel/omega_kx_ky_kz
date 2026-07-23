
    module fourierTR
      implicit none
      real,parameter :: pi=3.141592654
      complex,parameter :: ci=cmplx(0.,1.)
      integer,allocatable:: iwk(:)
      real,allocatable:: wk(:)

    contains

      subroutine fft_init(n)
      implicit none
      integer,intent(in) :: n
      allocate(iwk(6*n+150),wk(6*n+150))
      end subroutine

      subroutine fft(arr,n)
      implicit none
      integer,intent(in) :: n
      complex,intent(inout) :: arr(n)
      call fftcc(arr,n,iwk,wk)
      end subroutine

      subroutine fft_final()
      deallocate(iwk,wk)
      end subroutine

      subroutine fft_reorder(arr,n)
      implicit none
      integer,intent(in) :: n
      complex,intent(inout) :: arr(n)
      call fftcc(arr,n,iwk,wk)
      call reorder(arr,n)
      end subroutine

      subroutine fft2d(arr,n,m)
      implicit none
      integer,intent(in) :: n,m
      complex,intent(inout) :: arr(n,m)
      integer i
      do i=1,m
        call fftcc(arr(:,i),n,iwk,wk)
      enddo
      do i=1,n
        call fftcc(arr(i,:),m,iwk,wk)
      enddo
      end subroutine

      subroutine fft3d(green,nx,nz,nt)
      implicit none
      integer,intent(in) :: nx,nz,nt
      complex,intent(inout) :: green(nx,nz,nt)
      integer ix,iz,it
      do it=1,nt
      do iz=1,nz
        call fftcc(green(:,iz,it),nx,iwk,wk)
      enddo
      enddo
      do it=1,nt
      do ix=1,nx
        call fftcc(green(ix,:,it),nz,iwk,wk)
      enddo
      enddo
      do iz=1,nz
      do ix=1,nx
        call fftcc(green(ix,iz,:),nt,iwk,wk)
      enddo
      enddo
      end subroutine

      subroutine fft2d_reorder(arr,n,m)
      implicit none
      integer,intent(in) :: n,m
      complex,intent(inout) :: arr(n,m)
      integer i
      do i=1,m
        call fft_reorder(arr(:,i),n)
      enddo
      do i=1,n
        call fft_reorder(arr(i,:),m)
      enddo
      end subroutine

      subroutine reorder(cv,nx)
      implicit none
      integer,intent(in) :: nx
      complex,intent(inout) :: cv(nx)
      complex :: tmp(nx)
      integer n1,n2
      if(mod(nx,2).eq.0) then !! even nx reorder
        n1=nx/2+1
        n2=nx/2-1
        tmp(1:n2)=cv(n1+1:nx)
        tmp(n2+1:)=cv(1:n1)
        cv(1:nx)=tmp(1:nx)
      else !! odd nx reorder
        n1=(nx+1)/2
        tmp(1:n1-1)=cv(n1+1:nx)
        tmp(n1:nx)=cv(1:n1)
        cv(1:nx)=tmp(1:nx)
      endif
      return
      end subroutine

      subroutine fftorder(nx,cv)
      implicit none
      integer,intent(in) :: nx
      complex,intent(inout) :: cv(nx)
      complex :: tmp(nx)
      integer n1,n2
      if(mod(nx,2).eq.0) then !! even nx reorder
        n1=nx/2+1
        n2=nx/2-1
        tmp(1:n1)=cv(n2+1:nx)
        tmp(n1+1:)=cv(1:n2)
        cv(1:nx)=tmp(1:nx)
      else !! odd nx reorder
        n1=(nx+1)/2
        tmp(1:n1)=cv(n1:nx)
        tmp(n1+1:nx)=cv(1:n1-1)
        cv(1:nx)=tmp(1:nx)
      endif
      return
      end subroutine

      subroutine fftorder3d(green,nx,nz,nt)
      implicit none
      integer,intent(in) :: nx,nz,nt
      complex,intent(inout) :: green(nx,nz,nt)
      integer ix,iz,it
      do it=1,nt
      do iz=1,nz
        call fftorder(nx,green(:,iz,it))
      enddo
      enddo
      do it=1,nt
      do ix=1,nx
        call fftorder(nz,green(ix,:,it))
      enddo
      enddo
      do iz=1,nz
      do ix=1,nx
        call fftorder(nt,green(ix,iz,:))
      enddo
      enddo
      end subroutine

    end module
