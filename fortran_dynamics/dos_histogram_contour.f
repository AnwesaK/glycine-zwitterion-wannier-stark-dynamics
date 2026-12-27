c ==============================================================================
c 2D Joint Probability Contour & Conditional Histogram Generator for (omega, R)
c Method: Quadtree-Binning Density Estimator (honjo) + Conditional <omega>(R)
c System: Aqueous Zwitterionic Glycine-d5 (+D3N-CD2-COO-) in 63 D2O (74 ps NVE)
c
c HOW TO RUN FOR BOTH DOMAINS (change 'is_solvation_shell' and 'nst' below):
c   1. Carboxylate (-COO-) Hydration Shell:
c        is_solvation_shell = .true.,  nst = 8632,   wavg = 2285.7485670170245d0
c        Input  : omega_roo_roh_ac_solv_strict.dat
c        Output : dos_id_dis.con  (rename/copy to dos_id_dis.txt for plotting)
c   2. Bulk Solvent (D2O):
c        is_solvation_shell = .false., nst = 614754, wavg = 2357.68d0
c        Input  : omega_roo_roh_ac_bulk_strict.dat
c        Output : dos_id_dis_w.con (rename/copy to dos_id_dis_w.txt for plotting)
c ==============================================================================

      program dos_histogram
      implicit real*8 (a-h,o-z)
      logical is_solvation_shell

c     --- User-adjustable domain toggle & sample count (74 ps trajectory) ---
      parameter (is_solvation_shell = .true.)
      parameter (nst = 8632)
c     For Bulk D2O, set: is_solvation_shell = .false., nst = 614754

      parameter (delta=5.0d0, blue=100.0d0, red=-100.0d0, nbin=100)
      dimension rho_db(nst),roo_db(nst)
      dimension rho_dr(nst),roo_dr(nst)
      dimension rho_dz(nst),roo_dz(nst)
      dimension delxh(nbin),delxo(nbin)
      dimension dist_ho_b(nbin),dist_o_b(nbin)
      dimension dist_ho_r(nbin),dist_o_r(nbin)
      dimension dist_ho_z(nbin),dist_o_z(nbin)
      dimension rhof(nst),roof(nst),fref(nst)
      dimension ahof(nst)
      dimension delxw(nbin)
      dimension dist_ang1(nbin),dist_ang2(nbin),dist_ang3(nbin),
     & dist_ang4(nbin),dist_anga(nbin)
      dimension freq_a1(nst),freq_a2(nst)
      dimension freq_a3(nst),freq_a4(nst)

      if (is_solvation_shell) then
         wavg = 2285.7485670170245d0
         open(unit=15,file='omega_roo_roh_ac_solv_strict.dat',status='old')
         open(unit=3,file='dos_id_dis.con',status='unknown')
         open(unit=4,file='dos_io_dis.con',status='unknown')
         open(unit=49,file='rid_w_dis.dat',status='unknown')
         open(unit=50,file='rio_w_dis.dat',status='unknown')
         open(unit=51,file='w_angle_dis.dat',status='unknown')
         open(unit=52,file='contavgid_dis.dat',status='unknown')
         open(unit=53,file='contavgio_dis.dat',status='unknown')
      else
         wavg = 2357.68d0
         open(unit=15,file='omega_roo_roh_ac_bulk_strict.dat',status='old')
         open(unit=3,file='dos_id_dis_w.con',status='unknown')
         open(unit=4,file='dos_io_dis_w.con',status='unknown')
         open(unit=49,file='rid_w_dis_w.dat',status='unknown')
         open(unit=50,file='rio_w_dis_w.dat',status='unknown')
         open(unit=51,file='w_angle_dis_w.dat',status='unknown')
         open(unit=52,file='contavgid_dis_w.dat',status='unknown')
         open(unit=53,file='contavgio_dis_w.dat',status='unknown')
      endif

      do i=1,nst
         read(15,*,iostat=io)n,time,fref(i),rhof(i),roof(i),ahof(i),tag,
     &znearest
         if(io.ne.0)then
            write(6,*)'!!!!!!!   Check Input file !!!!!!!!'
            exit
         endif
      enddo 

      rho_min=armin(nst,rhof)
      rho_max=armax(nst,rhof)
      roo_min=armin(nst,roof)
      roo_max=armax(nst,roof)
      w_min=armin(nst,fref)
      w_max=armax(nst,fref)
      aho_min=armin(nst,ahof)
      aho_max=armax(nst,ahof)

      write(6,*)w_min,w_max,rho_min,rho_max,roo_min,roo_max,aho_min
     & , aho_max

      call honjo(3,rho_min,rho_max,w_min,w_max,nst,rhof,fref)
      call honjo(4,roo_min,roo_max,w_min,w_max,nst,roof,fref)
      call zavgw_fixR(52,nst,rho_min,rho_max,rhof,fref)
      call zavgw_fixR(53,nst,roo_min,roo_max,roof,fref)
     
       ib=0
       ir=0
       iz=0
       do i=1,nst
          dfr = fref(i) - wavg
          if(dfr.ge.blue-delta.and.dfr.le.blue+delta)then
             ib = ib + 1
             rho_db(ib) = rhof(i)
             roo_db(ib) = roof(i)
          endif
          if(dfr.ge.red-delta.and.dfr.le.red+delta)then
             ir = ir + 1
             rho_dr(ir) = rhof(i)
             roo_dr(ir) = roof(i)
          endif
          if(dfr.ge.-delta.and.dfr.le.delta)then
             iz = iz + 1
             rho_dz(iz) = rhof(i)
             roo_dz(iz) = roof(i)
          endif
       enddo

       ia1=0
       ia2=0
       ia3=0
       ia4=0
       do i=1,nst
          if(ahof(i).ge.0.d0.and.ahof(i).le.10.d0)then
             ia1 = ia1 + 1
             freq_a1(ia1) = fref(i)
          endif
          if(ahof(i).gt.10.d0.and.ahof(i).le.20.d0)then
             ia2 = ia2 + 1
             freq_a2(ia2) = fref(i)
          endif
          if(ahof(i).gt.20.d0.and.ahof(i).le.30.d0)then
             ia3 = ia3 + 1
             freq_a3(ia3) = fref(i)
          endif
          if(ahof(i).gt.30.d0.and.ahof(i).le.40.d0)then
             ia4 = ia4 + 1
             freq_a4(ia4) = fref(i)
          endif
       enddo

       call zhistogram(ib,rho_min,rho_max,rho_db,delxh,dist_ho_b)
       call zhistogram(ib,roo_min,roo_max,roo_db,delxo,dist_o_b)

       call zhistogram(ir,rho_min,rho_max,rho_dr,delxh,dist_ho_r)
       call zhistogram(ir,roo_min,roo_max,roo_dr,delxo,dist_o_r)

       call zhistogram(iz,rho_min,rho_max,rho_dz,delxh,dist_ho_z)
       call zhistogram(iz,roo_min,roo_max,roo_dz,delxo,dist_o_z)

       call zhistogram(ia1,w_min,w_max,freq_a1,delxw,dist_ang1)
       call zhistogram(ia2,w_min,w_max,freq_a2,delxw,dist_ang2)
       call zhistogram(ia3,w_min,w_max,freq_a3,delxw,dist_ang3)
       call zhistogram(ia4,w_min,w_max,freq_a4,delxw,dist_ang4)

       call zhistogram(nst,w_min,w_max,fref,delxw,dist_anga)

      do i=1,nbin
         write(49,*)delxh(i),dist_ho_b(i),dist_ho_r(i),
     &dist_ho_z(i)
         write(50,*)delxo(i),dist_o_b(i),dist_o_r(i),
     &dist_o_z(i)
         write(51,99)delxw(i),dist_ang1(i)/nst,dist_ang2(i)/nst,
     &dist_ang3(i)/nst,dist_ang4(i)/nst,dist_anga(i)/nst
      enddo

99    format(F9.4,1x,5(F10.8,1x))
      stop
      end
      subroutine zavgw_fixR(nf,nc,xmin,xmax,xd,yd)
      implicit real*8 (a-h,o-z)
      parameter (step=0.04)
      dimension xd(nc),yd(nc)

      nbin2 = int(dabs(xmax - xmin)/step)+1
 
      do j=1,nbin2-1
            zmin = xmin+ dble(j-1)*step
            zmax = xmin+ dble(j)*step
         ydsum = 0.0
         ly = 0
         do i=1,nc
            if(xd(i).ge.zmin.and.xd(i).lt.zmax) then
                 ydsum = ydsum + yd(i) 
                 ly = ly + 1
            endif
         enddo
         if(ly.gt.0)then
         write(nf,*)(zmin+zmax)/2.d0, ydsum/ly
         endif
      enddo
      return
      end

      subroutine zhistogram(nc,wmin,wmax,signal,delw,zhist)
      implicit real*8 (a-h,o-z)
      parameter (nbin=100)
      dimension zhist(nbin),wbins(nbin+1),signal(nc),delw(nbin)
   
c     width of the bin  
      width = (wmax - wmin)/nbin

c     wbins(i) - frequency array (x-axis)
      do i=1,nbin+1
         wbins(i) = (wmin + (i-1)*width) 
      enddo

c     array initialization hist(i) - the distribution 
      do i=1,nbin
         zhist(i) = 0.0
      enddo

c     histogram
      do j=1,nc
         do k=1,nbin
            zmin = wbins(k)
            zmax = wbins(k+1)
            if(signal(j).ge.zmin.and.signal(j).le.zmax) then
               zhist(k) = zhist(k) + 1.d0
            endif
            delw(k) = ((wbins(k) + wbins(k+1))/2.d0) 
         enddo
      enddo
      return
      end

      function armin(n,a)
      implicit real*8 (a-h,o-z)
      dimension a(n)

      armin= a(1)
      do i=2,n
         if(a(i).lt.armin)then
            armin = a(i)
         endif
      enddo 
      return 
      end

      function armax(n,a)
      implicit real*8 (a-h,o-z)
      dimension a(n)

      armax = a(1)
      do i=2,n
         if(a(i).gt.armax)then
            armax = a(i)
         endif
      enddo 
      return 
      end

      subroutine honjo(nfil,xminr,xmaxr,yminr,ymaxr,npts,xo,yo)
      implicit real*8 (a-h,o-z)
      dimension iwork(512,512)
      dimension xo(npts),yo(npts)
      dimension xr(npts),yr(npts)

      ndepth = 5
      ngrid = 2**ndepth
      resol = 1.0/(2.d0**ndepth)

      do 40 iw=1,ngrid
      do 50 jw=1,ngrid
      iwork(iw,jw) = 0
50    continue
40    continue

      do 10 j =1,npts
         x = (xo(j) - xminr)/(xmaxr - xminr)
         y = (yo(j) - yminr)/(ymaxr - yminr)

         xmin = 0.d0
         xmax = 1.d0
         ymin = 0.d0
         ymax = 1.d0
        
c        identify the bin
         do 20 i=1,ndepth
            cx = (xmax + xmin)/2.d0
            cy = (ymax + ymin)/2.d0

            if(x.le.cx.and.y.le.cy)then
               xmax = cx
               ymax = cy
            elseif(x.gt.cx.and.y.le.cy)then
               xmin = cx
               ymax = cy
            elseif(x.le.cx.and.y.gt.cy)then
               xmax = cx
               ymin = cy
            elseif(x.gt.cx.and.y.gt.cy)then
               xmin = cx
               ymin = cy
            endif
20       continue
         xr(j) = xmax/resol
         yr(j) = ymax/resol
10    continue

c     count the number of times a particular bin is visited
      do 30 k=1,npts
         iwork(int(xr(k)),int(yr(k))) = iwork(int(xr(k)),int(yr(k)))+1 
30    continue

c     write center of each bin (xf, yf) and visit count
      do 60 iw=1,ngrid
      maxp = -1
      w = 0
         do 70 jw=1,ngrid
            x = (iw*resol + (iw-1)*resol)/2.d0
            y = (jw*resol + (jw-1)*resol)/2.d0
            xf = x*(xmaxr - xminr) + xminr
            yf = y*(ymaxr - yminr) + yminr
            write(nfil,*)xf,yf,iwork(iw,jw) 
70       continue
60    continue

      return
      end

