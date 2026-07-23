           complex,allocatable:: u(:),tmp(:,:)
           character*4 it4
       open(11,file="conect.dat")  
       read(11,*) nxe,nze
       read(11,*) tmax,fmax,dt,df,dx,dz        
       read(11,*) dkx,dkz
       read(11,*) nkx,nkz   
       read(11,*) nt
       close(11)
          np=(2*nkx+1)*(2*nkz+1)
          print *,"np=",np,nkx,nkz
       allocate(u(np),tmp(nxe,nze))
         print *,"aqllocation"
!
           do it=1,nt,50
           print *,"it=",it
           write(it4,"(i4.4)") it
           open(11,file="time_kx_kz_snap."//it4,recl=8*np,access="direct")
           read(11,rec=1)(u(ip),ip=1,np) 
           call inverse_2d_transform(np,u,nkx,nkz,nxe,nze,tmp,dkx,dkz,dx,dz)
           close(11)
           open(10,file="time_x_z_snap."//it4,recl=4*nze,access="direct")
           do ix=1,nxe
           write(10,rec=ix) (real(tmp(ix,iz)),iz=1,nze) 
           enddo
           close(10)
           enddo
!
           stop
           end

            
      subroutine inverse_2d_transform(np,coeff,nkx,nkz,nxe,nze,dv,dkx,dkz,dx,dz)
      integer nxe,nze,ix,iz,ikx,ikz,nkx,nkz,ikxz,np
      complex coeff(np)
      complex dv(nxe,nze)
      complex kx_kz(np)
      real*4 pi,xx,zz,dkx,dkz,dx,dz
      complex a,s,ci
      ci=cmplx(0.0,1.0)
      dv=0.0
      pi=3.141592654
      do ix=1,nxe
      xx=(float(ix)-1.0)*dx
      do iz=1,nze
      zz=(float(iz)-1.0)*dz
!
           ikxz=0
           do ikz=-nkz,nkz
           do ikx=-nkx,nkx
           ikxz=ikxz+1
           a=cexp(2.*pi*ci*(ikx*dkx*xx+ikz*dkz*zz))
           kx_kz(ikxz)=a
           enddo
           enddo
!
           ikxz=0
           s=0.0
           do ikz=-nkz,nkz
           do ikx=-nkx,nkx
           ikxz=ikxz+1 
           s=s+coeff(ikxz)*kx_kz(ikxz)
           enddo
           enddo
!
          dv(ix,iz)=s
      enddo
      enddo
!
      return
      end
