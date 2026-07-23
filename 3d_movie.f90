           complex,allocatable:: u(:),tmp(:,:,:),trace(:,:)
           character*4 it4
       open(11,file="vp_coeff.asc")
       read(11,*) nxe,nye,nze
       read(11,*) nkx,nky,nkz
       read(11,*) dkx,dky,dkz
       read(11,*) dx,dy,dz
       read(11,*) np 
       close(11)
          ncut=4
          new_nxe=nxe/ncut
          new_nye=nye/ncut
          new_nze=nze/ncut
          ddx=dx*ncut
          ddy=dy*ncut
          ddy=dz*ncut
          np=(2*nkx+1)*(2*nky+1)*(2*nkz+1)
       allocate(u(np),tmp(new_nxe,new_nye,new_nze))
          print *,"np=",np,nkx,nkz
         print *,"aqllocation"
            call system("rm -rf snap3d")
            call system("mkdir  snap3d")
!
           nt=1250 
           allocate(trace(new_nxe,nt))
           itt=0
           do it=10,nt,10
           itt=itt+1
           print *,"it=",it,itt
           write(it4,"(i4.4)") it
           open(11,file="./work/sponge_time_kx_ky_kz_snap."//it4,recl=8*np,access="direct")
           read(11,rec=1)(u(ip),ip=1,np) 
           close(11)
           print *,"before"
      call inverse_3d_transform(np,u,nkx,nky,nkz,new_nxe,new_nye,new_nze,tmp,dkx,dky,dkz,ddx,ddy,ddz)
           print *,"after"
           open(10,file="./snap3d/sponge_time_x_y_z_snap."//it4,recl=4*new_nxe,access="direct")
           iz=20/ncut
           do iy=1,new_nye
           write(10,rec=iy) (real(tmp(ix,iy,iz)),ix=1,new_nxe) 
           enddo
           do ix=1,new_nxe
           trace(ix,itt)=tmp(ix,121,7)
           enddo
           close(10)
           enddo
!
           ntt=itt
           open(10,file="./snap3d/trace.bin",recl=4*ntt,access="direct")
           do ix=1,new_nxe
           write(10,rec=ix) (real(trace(ix,it)),it=1,ntt)
           enddo
           open(11,file="ntt")
           write(11,*) ntt 
           write(*,*) ntt 
           close(11)
           stop
           end
      subroutine inverse_3d_transform(np,coeff,nkx,nky,nkz,nxe,nye,nze,dv,dkx,dky,dkz,dx,dy,dz)
      integer nxe,nye,nze,ix,iy,iz,ikx,iky,ikz,nkx,nky,nkz,ikxz,np
      complex coeff(np)
      complex dv(nxe,nye,nze)
      real*4 pi,xx,yy,zz,dkx,dky,dkz,dx,dy,dz
      complex a,s,ci
      ci=cmplx(0.0,1.0)
      dv=0.0
      pi=3.141592654
      do ix=1,nxe
      print *,"ix=",ix 
      xx=(float(ix)-1.0)*dx
      do iy=1,nye
      yy=(float(iy)-1.0)*dy
      do iz=1,nze
      zz=(float(iz)-1.0)*dz
!
           ikxz=0
           s=0.0
           do ikz=-nkz,nkz
           do iky=-nky,nky
           do ikx=-nkx,nkx
           ikxz=ikxz+1 
           s=s+coeff(ikxz)*cexp(2.*pi*ci*(ikx*dkx*xx+iky*dky*yy+ikz*dkz*zz))
           enddo
           enddo
           enddo
!
          dv(ix,iy,iz)=s
      enddo
      enddo
      enddo
!
      return
      end

