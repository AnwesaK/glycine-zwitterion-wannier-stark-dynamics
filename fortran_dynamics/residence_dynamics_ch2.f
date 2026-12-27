c ==============================================================================
c Fast Continuous & Intermittent Hydration-Shell Residence Dynamics S_R(t)
c Target Group: Methylene (-CD2-, atoms 9..10, rcut_res = 4.20 A)
c ==============================================================================
      program res_ch2_fast
      implicit none
      integer it(12500,200)
      real cx(12500,200),cy(12500,200),cz(12500,200)
      real vx(12500,200),vy(12500,200),vz(12500,200)
      real h(12500,9:10,11:73),h1(12500,9:10,11:73),hu(12500,9:10,11:73)
      real avau1hal(12500),avau2hal(12500),an(12500)
      real boxl,au2a,rcut_res,dx,dy,dz,roo,time
      real dm1hal,dm2hal,avau10hal,avau20hal
      integer j_start,j_end,ntotal,ntdif,natom,n2ps,i,j,k,kk,m

      j_start  = 9
      j_end    = 10
      rcut_res = 4.20
      boxl     = 12.418
      au2a     = 0.529177
      n2ps     = int(2000.0/(0.12094*50.0))
      ntotal   = 12000
      ntdif    = ntotal/2 - 10
      natom    = 199

      open(unit=51,file='TRAJECTORY_TOT_50',status='old')
      open(unit=53,file='res_2ps_zgly_ch2.dat')
      open(unit=54,file='res_int_zgly_ch2.dat')

      do k=1,ntdif
        avau1hal(k)=0.0
        avau2hal(k)=0.0
        an(k)=0.0
      enddo

      do i=1,ntotal
        do j=1,natom
          read(51,*) it(i,j),cx(i,j),cy(i,j),cz(i,j),
     &               vx(i,j),vy(i,j),vz(i,j)
        enddo
        do j=j_start,j_end
          do m=11,73
            dx=(cx(i,m)-cx(i,j))*au2a
            dy=(cy(i,m)-cy(i,j))*au2a
            dz=(cz(i,m)-cz(i,j))*au2a
            dx=dx-boxl*anint(dx/boxl)
            dy=dy-boxl*anint(dy/boxl)
            dz=dz-boxl*anint(dz/boxl)
            roo=sqrt(dx*dx+dy*dy+dz*dz)
            if (roo.le.rcut_res) then
              h(i,j,m)=1.0
            else
              h(i,j,m)=0.0
            endif
          enddo
        enddo
      enddo

      do i=1,ntotal-n2ps
        do j=j_start,j_end
          do m=11,73
            if (h(i,j,m).eq.1.0) then
              hu(i,j,m)=1.0
            else
              hu(i,j,m)=0.0
              do kk=i,i+n2ps
                if (h(kk,j,m).eq.1.0) then
                  hu(i,j,m)=1.0
                  exit
                endif
              enddo
            endif
          enddo
        enddo
      enddo

      do i=1,ntotal
        do k=1,ntdif
          if (i+k.le.ntotal-n2ps) then
            dm1hal=0.0
            dm2hal=0.0
            do j=j_start,j_end
              do m=11,73
                an(k)=an(k)+1.0
                dm2hal=dm2hal+h(i,j,m)*h(i+k-1,j,m)
                if (k.eq.1) then
                  h1(i+k-1,j,m)=hu(i+k-1,j,m)
                else
                  h1(i+k-1,j,m)=h1(i+k-2,j,m)*hu(i+k-1,j,m)
                endif
                dm1hal=dm1hal+h(i,j,m)*h1(i+k-1,j,m)
              enddo
            enddo
            avau1hal(k)=avau1hal(k)+dm1hal
            avau2hal(k)=avau2hal(k)+dm2hal
          endif
        enddo
      enddo

      do k=1,ntdif
        avau1hal(k)=avau1hal(k)/an(k)
        avau2hal(k)=avau2hal(k)/an(k)
      enddo

      avau10hal=avau1hal(1)
      avau20hal=avau2hal(1)

      do k=1,ntdif
        avau1hal(k)=avau1hal(k)/avau10hal
        avau2hal(k)=avau2hal(k)/avau20hal
        time=float(k)*5.0*10.0*0.12094/1000.0
        write(53,222) time,avau1hal(k),avau1hal(k)
        write(54,222) time,avau2hal(k),avau2hal(k)
      enddo

222   format(2x,3f14.9)
      stop
      end

