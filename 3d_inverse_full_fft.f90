       implicit none
       complex*16,allocatable:: v(:,:,:)
       complex,allocatable:: trace(:,:),coeff(:) 
       complex dummy
       real*8 s
       real*8 wk(100000)
       integer iwk(100000)
       real dx,dy,dz,dkx,dky,dkz,xmax,ymax,zmax,pi,fmax,df
       integer ip,ix,iy,iz,ikx,iky,ikz,nxe,nye,nze,nkx,nky,nkz,np,ikxz,nhx,nhy,nhz,irec
       integer ifreq,nfreq 
       character*80  file1,file2
       character*80  file3,file4
       character*80  file5,file6
       character*5 ifreq5,ishot5
! 
        call system("rm -rf snap3d")
        call system("rm -rf real_snap3d")
        call system("mkdir  snap3d")
        call system("mkdir  real_snap3d")
        open(11,file="vp_coeff.asc")
        read(11,*) nxe,nye,nze
        read(11,*) nkx,nky,nkz
        read(11,*) dkx,dky,dkz
        read(11,*) dx,dy,dz
        read(11,*) np
        close(11) 
11   format(a80)
       open(11,file="conect.dat")
       read(11,*) fmax,nfreq,df
       close(11)
       allocate(v(nxe,nye,nze),trace(nxe,nfreq)) 
       allocate(coeff(np))
      if(mod(nxe,2).eq.0)  nhx=nxe/2
      if(mod(nye,2).eq.0)  nhy=nye/2
      if(mod(nze,2).eq.0)  nhz=nze/2
      if(mod(nxe,2).eq.1)  nhx=(nxe+1)/2
      if(mod(nye,2).eq.1)  nhy=(nye+1)/2
      if(mod(nze,2).eq.1)  nhz=(nze+1)/2
           do ifreq=1,nfreq
           write(*,*) ifreq
           write(ifreq5,"(i5.5)") ifreq
           write(ishot5,"(i5.5)") 1
           open(11,file="./true_wavefield/true."//ifreq5//"."//ishot5,form="formatted")
           do ip=1,np
           read(11,*) ix,coeff(ip)
           enddo
           close(11)
55   format(i10,4(1x,e14.7))
      v=0.0
      ikxz=0
      do ikz=nkz,-nkz,-1
      do iky=nky,-nky,-1
      do ikx=nkx,-nkx,-1
      ikxz=ikxz+1 
      v(nhx+ikx,nhy+iky,nhz+ikz)=coeff(ikxz)
      enddo
      enddo
      enddo
!
     call fftorder3d(v,nxe,nye,nze)
     v=dconjg(v)
!
! do fft in z direction
!
       print *,"z fft"
       do ix=1,nxe
       do iy=1,nye
       call zfft1d(v(ix,iy,:),nze,iwk,wk)
       enddo
       enddo
!
       print *,"y fft"
       do ix=1,nxe
       do iz=1,nze
       call zfft1d(v(ix,:,iz),nye,iwk,wk)
       enddo
       enddo
!
       print *,"x fft"
       do iy=1,nxe
       do iz=1,nze
       call zfft1d(v(:,iy,iz),nxe,iwk,wk)
       enddo
       enddo
!
       open(11,file="./snap3d/freq_snap."//ifreq5//"."//ishot5,recl=8*nze,access="direct",form="unformatted")
       irec=0
       do iy=1,nye
       do ix=1,nxe
       irec=irec+1
       write(11,rec=irec) (cmplx(v(ix,iy,iz)),iz=1,nze)
       enddo
       enddo
       close(11)  
 
       open(11,file="./real_snap3d/freq_snap."//ifreq5//"."//ishot5,recl=4*nze,access="direct",form="unformatted")
       irec=0
       do iy=1,nye
       do ix=1,nxe
       irec=irec+1
       write(11,rec=irec) (real(cmplx(v(ix,iy,iz))),iz=1,nze)
       enddo
       enddo
       close(11)  
       do ix=1,nxe
       trace(ix,ifreq)=v(ix,nye/2,25)
       enddo
!
       enddo ! ifreq 
!
       open(11,file="freq_sponge_trace.asc",form="formatted")
       do ix=1,nxe
       do ifreq=1,nfreq
       write(11,*)ix,ifreq+1,trace(ix,ifreq) 
       enddo
       enddo
       close(11)
       stop
       end
      subroutine fftorder(nx,cv)
      implicit none
      integer,intent(in) :: nx
      complex*16,intent(inout) :: cv(nx)
      complex*16 :: tmp(nx)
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

      subroutine fftorder3d(green,nx,ny,nz)
      implicit none
      integer,intent(in) :: nx,ny,nz
      complex*16,intent(inout) :: green(nx,ny,nz)
      integer ix,iy,iz
      do ix=1,nx
      do iy=1,ny
        call fftorder(nz,green(ix,iy,:))
      enddo
      enddo
      do ix=1,nx
      do iz=1,nz
        call fftorder(ny,green(ix,:,iz))
      enddo
      enddo
      do iy=1,ny
      do iz=1,nz
        call fftorder(nx,green(:,iy,iz))
      enddo
      enddo
      end subroutine

      subroutine zfft1d(w,n,iwk,wk)
      complex*16 w(1)
      real*8 wk(1)
      integer iwk(1),n
      call dfftcc(w,n,iwk,wk)
      return
      end 
      subroutine dfftcc (a,n,iwk,wk)
!                                  specifications for arguments
      integer            n,iwk(1)
      real*8               wk(1)
      complex*16            a(n)
!                                  specifications for local variables
      integer            i,iam,iap,ibm,ibp,ic,icc,icf,ick,id,idm1,ii,&
                        ija,ikb,ikt,ill,im,ird,isf,isk,isp,iss,ita,itb,&
                        j,ja,jf,jj,jk,k,k0,k1,k2,k3,ka,kb,kd2,kf,kh,kn,&
                        kt,ktp,l,l1,m,mm,mm1,mp
      real*8               cm,sm,c1,c2,c3,s1,s2,s3,c30,rad,a0,a1,a4,b4,&
                        a2,a3,b0,b1,b2,b3,zero,half,one,two,z0(2),&
                        z1(2),z2(2),z3(2),z4(2)
      complex*16            za0,za1,za2,za3,za4,ak2
      equivalence        (za0,z0(1)),(za1,z1(1)),(za2,z2(1)),&
                        (za3,z3(1)),(a0,z0(1)),(b0,z0(2)),(a1,z1(1)),&
                        (b1,z1(2)),(a2,z2(1)),(b2,z2(2)),(a3,z3(1)),&
                        (b3,z3(2)),(za4,z4(1)),(z4(1),a4),(z4(2),b4)
      data               rad/6.283185d0/, c30/.8660254d0/
      data               zero,half,one,two/0.0d0,0.5d0,1.0d0,2.0d0/
!                                  first executable statement
      if (n .eq. 1) go to 9005
      k = n
      m = 0
      j = 2
      jj = 4
      jf = 0
!                                  determine the square factors of n
      iwk(1) = 1
    5 i = k/jj
      if (i*jj .ne. k) go to 10
      m = m+1
      iwk(m+1) = j
      k = i
      go to 5
   10 j = j + 2
      if (j .eq. 4) j = 3
      jj = j * j
      if (jj .le. k) go to 5
      kt = m
!                                  determine the remaining factors of n
      j = 2
   15 i = k / j
      if (i*j .ne. k) go to 20
      m = m + 1
      iwk(m+1) = j
      k = i
      go to 15
   20 j = j + 1
      if (j .eq. 3) go to 15
      j = j + 1
      if(j.le.k) go to 15
      k = iwk(m+1)
      if (iwk(kt+1) .gt. iwk(m+1)) k = iwk(kt+1)
      if(kt.le.0) go to 30
      ktp = kt + 2
      do 25  i = 1,kt
         j = ktp - i
         m = m+1
         iwk(m+1) = iwk(j)
   25 continue
   30 mp = m+1
      ic = mp+1
      id = ic+mp
      ill = id+mp
      ird = ill+mp+1
      icc = ird+mp
      iss = icc+mp
      ick = iss+mp
      isk = ick+k
      icf = isk+k
      isf = icf+k
      iap = isf+k
      kd2 = (k-1) / 2 + 1
      ibp = iap + kd2
      iam = ibp + kd2
      ibm = iam + kd2
      mm1 = m-1
      i = 1
   35 l = mp - i
      j = ic - i
      iwk(ill+l) = 0
      if ((iwk(j-1) + iwk(j)) .eq. 4) iwk(ill+l) = 1
      if (iwk(ill+l) .eq. 0) go to 40
      i = i + 1
      l = l - 1
      iwk(ill+l) = 0
   40 i = i + 1
      if(i.le.mm1) go to 35
      iwk(ill+1) = 0
      iwk(ill+mp) = 0
      iwk(ic) = 1
      iwk(id) = n
      do 45  j = 1,m
         k = iwk(j+1)
         iwk(ic+j) = iwk(ic+j-1) * k
         iwk(id+j) = iwk(id+j-1) / k
         wk(ird+j) = rad/iwk(ic+j)
         c1 = rad/k
         if (k .le. 2) go to 45
         wk(icc+j) = dcos(c1)
         wk(iss+j) = dsin(c1)
   45 continue
      mm = m
      if (iwk(ill+m) .eq. 1) mm = m - 1
      if (mm .le. 1) go to 50
      sm = iwk(ic+mm-2) * wk(ird+m)
      cm = dcos(sm)
      sm = dsin(sm)
   50 kb = 0
      kn = n
      jj = 0
      i = 1
      c1 = one
      s1 = zero
      l1 = 1
   55 if (iwk(ill+i+1) .eq. 1) go to 60
      kf = iwk(i+1)
      go to 65
   60 kf = 4
      i = i+1
   65 isp = iwk(id+i)
      if (l1 .eq. 1) go to 70
      s1 = jj * wk(ird+i)
      c1 = dcos(s1)
      s1 = dsin(s1)
!                                  factors of 2, 3, and 4 are
!                                  handled separately.
   70 if (kf .gt. 4) go to 140
      go to (75,75,90,115), kf
   75 k0 = kb + isp
      k2 = k0 + isp
      if (l1 .eq. 1) go to 85
   80 k0 = k0 - 1
      if (k0 .lt. kb) go to 190
      k2 = k2 - 1
      za4 = a(k2+1)
      a0 = a4*c1-b4*s1
      b0 = a4*s1+b4*c1
      a(k2+1) = a(k0+1)-za0
      a(k0+1) = a(k0+1)+za0
      go to 80
   85 k0 = k0 - 1
      if (k0 .lt. kb) go to 190
      k2 = k2 - 1
      ak2 = a(k2+1)
      a(k2+1) = a(k0+1)-ak2
      a(k0+1) = a(k0+1)+ak2
      go to 85
   90 if (l1 .eq. 1) go to 95
      c2 = c1 * c1 - s1 * s1
      s2 = two * c1 * s1
   95 ja = kb + isp - 1
      ka = ja + kb
      ikb = kb+1
      ija = ja+1
      do 110 ii = ikb,ija
         k0 = ka - ii + 1
         k1 = k0 + isp
         k2 = k1 + isp
         za0 = a(k0+1)
         if (l1 .eq. 1) go to 100
         za4 = a(k1+1)
         a1 = a4*c1-b4*s1
         b1 = a4*s1+b4*c1
         za4 = a(k2+1)
         a2 = a4*c2-b4*s2
         b2 = a4*s2+b4*c2
         go to 105
  100    za1 = a(k1+1)
         za2 = a(k2+1)
  105    a(k0+1) = dcmplx(a0+a1+a2,b0+b1+b2)
         a0 = -half * (a1+a2) + a0
         a1 = (a1-a2) * c30
         b0 = -half * (b1+b2) + b0
         b1 = (b1-b2) * c30
         a(k1+1) = dcmplx(a0-b1,b0+a1)
         a(k2+1) = dcmplx(a0+b1,b0-a1)
  110 continue
      go to 190
  115 if (l1 .eq. 1) go to 120
      c2 = c1 * c1 - s1 * s1
      s2 = two * c1 * s1
      c3 = c1 * c2 - s1 * s2
      s3 = s1 * c2 + c1 * s2
  120 ja = kb + isp - 1
      ka = ja + kb
      ikb = kb+1
      ija = ja+1
      do 135 ii = ikb,ija
         k0 = ka - ii + 1
         k1 = k0 + isp
         k2 = k1 + isp
         k3 = k2 + isp
         za0 = a(k0+1)
         if (l1 .eq. 1) go to 125
         za4 = a(k1+1)
         a1 = a4*c1-b4*s1
         b1 = a4*s1+b4*c1
         za4 = a(k2+1)
         a2 = a4*c2-b4*s2
         b2 = a4*s2+b4*c2
         za4 = a(k3+1)
         a3 = a4*c3-b4*s3
         b3 = a4*s3+b4*c3
         go to 130
  125    za1 = a(k1+1)
         za2 = a(k2+1)
         za3 = a(k3+1)
  130    a(k0+1) = dcmplx(a0+a2+a1+a3,b0+b2+b1+b3)
         a(k1+1) = dcmplx(a0+a2-a1-a3,b0+b2-b1-b3)
         a(k2+1) = dcmplx(a0-a2-b1+b3,b0-b2+a1-a3)
         a(k3+1) = dcmplx(a0-a2+b1-b3,b0-b2-a1+a3)
  135 continue
      go to 190
  140 jk = kf - 1
      kh = jk/2
      k3 = iwk(id+i-1)
      k0 = kb + isp
      if (l1 .eq. 1) go to 150
      k = jk - 1
      wk(icf+1) = c1
      wk(isf+1) = s1
      do 145 j = 1,k
         wk(icf+j+1) = wk(icf+j) * c1 - wk(isf+j) * s1
         wk(isf+j+1) = wk(icf+j) * s1 + wk(isf+j) * c1
  145 continue
  150 if (kf .eq. jf) go to 160
      c2 = wk(icc+i)
      wk(ick+1) = c2
      wk(ick+jk) = c2
      s2 = wk(iss+i)
      wk(isk+1) = s2
      wk(isk+jk) = -s2
      do 155 j = 1,kh
         k = jk - j
         wk(ick+k) = wk(ick+j) * c2 - wk(isk+j) * s2
         wk(ick+j+1) = wk(ick+k)
         wk(isk+j+1) = wk(ick+j) * s2 + wk(isk+j) * c2
         wk(isk+k) = -wk(isk+j+1)
  155 continue
  160 k0 = k0 - 1
      k1 = k0
      k2 = k0 + k3
      za0 = a(k0+1)
      a3 = a0
      b3 = b0
      do 175 j = 1,kh
         k1 = k1 + isp
         k2 = k2 - isp
         if (l1 .eq. 1) go to 165
         k = kf - j
         za4 = a(k1+1)
         a1 = a4*wk(icf+j)-b4*wk(isf+j)
         b1 = a4*wk(isf+j)+b4*wk(icf+j)
         za4 = a(k2+1)
         a2 = a4*wk(icf+k)-b4*wk(isf+k)
         b2 = a4*wk(isf+k)+b4*wk(icf+k)
         go to 170
  165    za1 = a(k1+1)
         za2 = a(k2+1)
  170    wk(iap+j) = a1 + a2
         wk(iam+j) = a1 - a2
         wk(ibp+j) = b1 + b2
         wk(ibm+j) = b1 - b2
         a3 = a1 + a2 + a3
         b3 = b1 + b2 + b3
  175 continue
      a(k0+1) = dcmplx(a3,b3)
      k1 = k0
      k2 = k0 + k3
      do 185 j = 1,kh
         k1 = k1 + isp
         k2 = k2 - isp
         jk = j
         a1 = a0
         b1 = b0
         a2 = zero
         b2 = zero
         do 180  k = 1,kh
            a1 = a1 + wk(iap+k) * wk(ick+jk)
            a2 = a2 + wk(iam+k) * wk(isk+jk)
            b1 = b1 + wk(ibp+k) * wk(ick+jk)
            b2 = b2 + wk(ibm+k) * wk(isk+jk)
            jk = jk + j
            if (jk .ge. kf) jk = jk - kf
  180    continue
         a(k1+1) = dcmplx(a1-b2,b1+a2)
         a(k2+1) = dcmplx(a1+b2,b1-a2)
  185 continue
      if (k0 .gt. kb) go to 160
      jf = kf
  190 if ( i .ge. mm ) go to 195
      i = i + 1
      go to 55
  195 i = mm
      l1 = 0
      kb = iwk(id+i-1) + kb
      if (kb .ge. kn) go to 215
  200 jj = iwk(ic+i-2) + jj
      if (jj .lt. iwk(ic+i-1)) go to 205
      i = i - 1
      jj = jj - iwk(ic+i)
      go to 200
  205 if (i .ne. mm) go to 210
      c2 = c1
      c1 = cm * c1 - sm * s1
      s1 = sm * c2 + cm * s1
      go to 70
  210 if (iwk(ill+i) .eq. 1) i = i + 1
      go to 55
  215 i = 1
      ja = kt - 1
      ka = ja + 1
      if(ja.lt.1) go to 225
      do 220  ii = 1,ja
         j = ka - ii
         iwk(j+1) = iwk(j+1) - 1
         i = iwk(j+1) + i
  220 continue
!                                  the result is now permuted to
!                                  normal order.
  225 if (kt .le. 0) go to 270
      j = 1
      i = 0
      kb = 0
  230 k2 = iwk(id+j) + kb
      k3 = k2
      jj = iwk(ic+j-1)
      jk = jj
      k0 = kb + jj
      isp = iwk(ic+j) - jj
  235 k = k0 + jj
  240 za4 = a(k0+1)
      a(k0+1) = a(k2+1)
      a(k2+1) = za4
      k0 = k0 + 1
      k2 = k2 + 1
      if (k0 .lt. k) go to 240
      k0 = k0 + isp
      k2 = k2 + isp
      if (k0 .lt. k3) go to 235
      if (k0 .ge. k3 + isp) go to 245
      k0 = k0 - iwk(id+j) + jj
      go to 235
  245 k3 = iwk(id+j) + k3
      if (k3 - kb .ge. iwk(id+j-1)) go to 250
      k2 = k3 + jk
      jk = jk + jj
      k0 = k3 - iwk(id+j) + jk
      go to 235
  250 if (j .ge. kt) go to 260
      k = iwk(j+1) + i
      j = j + 1
  255 i = i + 1
      iwk(ill+i) = j
      if (i .lt. k) go to 255
      go to 230
  260 kb = k3
      if (i .le. 0) go to 265
      j = iwk(ill+i)
      i = i - 1
      go to 230
  265 if (kb .ge. n) go to 270
      j = 1
      go to 230
  270 jk = iwk(ic+kt)
      isp = iwk(id+kt)
      m = m - kt
      kb = isp/jk-2
      if (kt .ge. m-1 ) go to 9005
      ita = ill+kb+1
      itb = ita+jk
      idm1 = id-1
      ikt = kt+1
      im = m+1
      do 275 j = ikt,im
         iwk(idm1+j) = iwk(idm1+j)/jk
  275 continue
      jj = 0
      do 290 j = 1,kb
         k = kt
  280    jj = iwk(id+k+1) + jj
         if (jj .lt. iwk(id+k)) go to 285
         jj = jj - iwk(id+k)
         k = k + 1
         go to 280
  285    iwk(ill+j) = jj
         if (jj .eq. j) iwk(ill+j) = -j
  290 continue
!                                  determine the permutation cycles
!                                  of length greater than or equal
!                                  to two.
      do 300  j = 1,kb
         if (iwk(ill+j) .le. 0) go to 300
         k2 = j
  295    k2 = iabs(iwk(ill+k2))
         if (k2 .eq. j) go to 300
         iwk(ill+k2) = -iwk(ill+k2)
         go to 295
  300 continue
!                                  reorder a following the
!                                  permutation cycles
      i = 0
      j = 0
      kb = 0
      kn = n
  305 j = j + 1
      if (iwk(ill+j) .lt. 0) go to 305
      k = iwk(ill+j)
      k0 = jk * k + kb
  310 za4 = a(k0+i+1)
      wk(ita+i) = a4
      wk(itb+i) = b4
      i = i + 1
      if (i .lt. jk) go to 310
      i = 0
  315 k = -iwk(ill+k)
      jj = k0
      k0 = jk * k + kb
  320 a(jj+i+1) = a(k0+i+1)
      i = i + 1
      if (i .lt. jk) go to 320
      i = 0
      if (k .ne. j) go to 315
  325 a(k0+i+1) = dcmplx(wk(ita+i),wk(itb+i))
      i = i + 1
      if (i .lt. jk) go to 325
      i = 0
      if (j .lt. k2) go to 305
      j = 0
      kb = kb + isp
      if (kb .lt. kn) go to 305
 9005 return
      end
      subroutine reorder(cv,nx)
      implicit none
      integer,intent(in) :: nx
      complex*16,intent(inout) :: cv(nx)
      complex*16 :: tmp(nx)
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

