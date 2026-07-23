               parameter(nx=676,ny=676,nz=201)
               real vp(nx,ny,nz),temp(nx,ny,nz)
               vp=2.25
               open(11,file="velocitying",recl=4*nz,access="direct",form="unformatted")
               irec=0
               do iy=1,ny
               do ix=1,nx
               irec=irec+1
               write(11,rec=irec) (vp(ix,iy,iz),iz=1,nz)
               enddo
               enddo
               close(11)
               stop
               end 

