      module fk
      contains

      subroutine genDamper(nx,damp,ndamp,dampmin,rho,dt)
      implicit none
      integer,intent(in) :: nx,ndamp
      real,intent(in) :: dampmin,rho(nx),dt
      real,intent(out):: damp(nx)
      real :: g(nx)
      integer ii,ix
      g(:)=1.
      do ix=1,ndamp
         g(ix)=dampmin+(1.-dampmin)*(ix-1)/(ndamp-1)
      enddo
      ii=0
      do ix=nx,nx-ndamp+1,-1
         ii=ii+1
         g(ix)=dampmin+(1.-dampmin)*(ii-1)/(ndamp-1)
      enddo
        open(10,file='dampx.out')
        do ix=1,nx
           write(10,*) ix,g(ix)
        enddo
        close(10)
      damp(:)=2.*(1.-g(:))/g(:)*rho(:)/dt
        open(10,file='damp.out')
        do ix=1,nx
           write(10,*) ix,damp(ix)
        enddo
        close(10)
      return
      end subroutine


          subroutine genkx(nx,dkx,kx)
          use fourierTR
          implicit none
          integer,intent(in)::nx
          real,intent(in) :: dkx
          complex,intent(out) :: kx(nx)
          integer ix,n1,n2
          n1=nx/2+1
          n2=nx/2-1
          do ix=1,nx/2+1
            kx(ix)=cmplx(2.*pi*(ix-1)*dkx,0.)
          enddo
          kx(n1+1:nx)=-kx(n2+1:1:-1)
          call reorder(kx,nx)
          return
          end subroutine

          subroutine genomega(nt,df,arr,att)
          use fourierTR
          implicit none
          integer,intent(in)::nt
          real,intent(in) :: df,att
          complex,intent(out) :: arr(nt)
          integer it,n1,n2
          if(mod(nt,2).eq.0) then !! even nt
            n1=nt/2+1
            n2=n1-1
          else !! odd nt
            n1=(nt+1)/2
            n2=n1
          endif
          do it=1,n1
            arr(it)=cmplx(2.*pi*(it-1)*df,att)
          enddo
          arr(n1+1:nt)=-conjg(arr(n2:2:-1))
          call reorder(arr,nt)
          return
          end subroutine

          subroutine genConvMat2dx(nx,nz,vec1,vec2,mat)
          implicit none
          integer,intent(in) :: nx,nz
          complex,intent(in) :: vec1(nx,nz),vec2(nx)
          complex,intent(out):: mat(nx*nz,nx*nz)
          complex :: submat(nx,nx)
          integer ilow,ihigh,i1,i2,icol,iz,irow,iv,ik
          integer grow,gcol
          mat(:,:)=cmplx(0.,0.)
          ilow=nz/2
          ihigh=nz/2+nz-1
       if(mod(nz,2).eq.1)then
          ilow=ilow+1
          ihigh=ihigh+1
       endif

          irow=0
          do iz=ilow,ihigh
            irow=irow+1

            i1=iz-(nz-1)
            i2=iz
            if(i1<1) i1=1
            if(i2>nz) i2=nz

            iv=i2+1
            do icol=i1,i2
              iv=iv-1
              ik=icol

              call genConvMat(nx,vec1(:,iv),vec2,submat)
              grow=nx*(irow-1)+1
              gcol=nx*(icol-1)+1
              mat(grow:grow+nx-1,gcol:gcol+nx-1)=submat(:,:)

              !print*,'indx',irow,icol,iv,ik,grow,gcol
            enddo
          enddo
          end subroutine

          subroutine genConvMat2dz(nx,nz,vec1,vec2,mat)
          implicit none
          integer,intent(in) :: nx,nz
          complex,intent(in) :: vec1(nx,nz),vec2(nz)
          complex,intent(out):: mat(nx*nz,nx*nz)
          complex :: submat(nx,nx),tmp(nx)
          integer ilow,ihigh,i1,i2,icol,iz,irow,iv,ik
          integer grow,gcol
          mat(:,:)=cmplx(0.,0.)
          ilow=nz/2
          ihigh=nz/2+nz-1
       if(mod(nz,2).eq.1)then
          ilow=ilow+1
          ihigh=ihigh+1
       endif

          irow=0
          do iz=ilow,ihigh
            irow=irow+1

            i1=iz-(nz-1)
            i2=iz
            if(i1<1) i1=1
            if(i2>nz) i2=nz

            iv=i2+1
            do icol=i1,i2
              iv=iv-1
              ik=icol

              tmp(:)=vec2(ik)!! ik->irow
              call genConvMat(nx,vec1(:,iv),tmp,submat)
              grow=nx*(irow-1)+1
              gcol=nx*(icol-1)+1
              mat(grow:grow+nx-1,gcol:gcol+nx-1)=submat(:,:)
              !print*, irow,icol,iv,ik,grow,gcol
            enddo
          enddo
          end subroutine

          subroutine genConvMat(nx,vec1,vec2,mat)
          implicit none
          integer,intent(in) :: nx
          complex,intent(in) :: vec1(nx),vec2(nx)
          complex,intent(out):: mat(nx,nx)
          integer ilow,ihigh,i1,i2,icol,iz,irow,iv,ik
          mat(:,:)=cmplx(0.,0.)
          ilow=nx/2
          ihigh=nx/2+nx-1
       if(mod(nx,2).eq.1)then
          ilow=ilow+1
          ihigh=ihigh+1
       endif

          irow=0
          do iz=ilow,ihigh
            irow=irow+1

            i1=iz-(nx-1)
            i2=iz
            if(i1<1) i1=1
            if(i2>nx) i2=nx

            iv=i2+1
            do icol=i1,i2
              iv=iv-1
              ik=icol

              mat(irow,icol)=vec1(iv)*vec2(ik)
            enddo
          enddo
          end subroutine

          subroutine genMat(nx,vec1,mat)
          implicit none
          integer,intent(in) :: nx
          complex,intent(in) :: vec1(nx)
          complex,intent(out):: mat(nx,nx)
          integer ilow,ihigh,i1,i2,icol,iz,irow,iv
          mat(:,:)=cmplx(0.,0.)
          ilow=nx/2
          ihigh=nx/2+nx-1

          irow=0
          do iz=ilow,ihigh
            irow=irow+1

            i1=iz-(nx-1)
            i2=iz
            if(i1<1) i1=1
            if(i2>nx) i2=nx

            iv=i2+1
            do icol=i1,i2
              iv=iv-1

              mat(irow,icol)=vec1(iv)
            enddo
          enddo
          end subroutine

      end module
