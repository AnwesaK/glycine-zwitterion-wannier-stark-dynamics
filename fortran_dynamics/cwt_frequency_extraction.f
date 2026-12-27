c ==============================================================================
c Continuous Wavelet Transform (CWT) Instantaneous Vibrational Frequency Analysis
c Method: Morlet Wavelet Ridge Extraction with Brent's Parabolic Maximization
c System: Aqueous Zwitterionic Glycine-d5 (+D3N-CD2-COO-) in 63 D2O (199 atoms)
c
c ADAPTING FOR OTHER VIBRATIONAL MODES:
c   This template extracts the 126 solvent O-D stretching frequencies (j = 11..73).
c   To extract solute stretching frequencies, update 'vectors_o2' bond pairs and
c   adjust the spectral window (flb_cm, fub_cm, freq_bulk) in 'subroutine wavelet':
c     1. Solvent O-D (D2O, 126 modes)   : flb_cm = 1800.0, fub_cm = 3000.0, freq_bulk = 2373.57653
c     2. Ammonium N-D (-ND3+, 3 modes)  : flb_cm = 2100.0, fub_cm = 2300.0,freq_bulk = 2200.0
c     3. Methylene C-D (-CD2-, 2 modes) : flb_cm = 1950.0, fub_cm = 2450.0,freq_bulk = 2200.0
c     4. Carboxylate C-O (-COO-, 2 modes): flb_cm = 1400.0, fub_cm = 1600.0,freq_bulk = 1500.0
c ==============================================================================

      program traj_aux
      implicit real*8 (a-h,o-z)
c     delt - time step in CPMD in atomic units
      parameter (autime_ps=2.418884326505d-5,delt=50.0)
c     nmolew - no of water molecules
c     nmode - no of OH vib modes
c     nconf - no of configurations from CPMD
c     if nconf is changed, change it in abswave and simpsn subroutines too.
      parameter (nmolew=63,nmode=2*nmolew,nconf=48790)
      dimension droh(nconf,nmolew,2),poh(nconf,nmolew,2)
c     ncts  - no of points in time series. ncts is less than or equal to nconf 
c     nw  - no. of points of wavelet transform
      parameter (nw = (nconf-1)/10+1, ncts= (nw-1)*10 + 1)
      dimension time(ncts),tsr(ncts),tsi(ncts)
      dimension timex(nw),zomega(nw),spect(nmode,nw)
      common/traj/tsr,tsi,time
     
      xinit = delt*1
      xend = delt*ncts

      call vectors_o2(nconf,nmolew,droh,poh) 

      itraj = 1
      do j=11,nmolew+10
         do mode=1,2      
            do i=1,ncts
               time(i) = dble(i)*delt
               tsr(i)= droh(i,j,mode)
               tsi(i)= poh(i,j,mode)
            enddo

            call wavelet(ncts,nw,xinit,xend,timex,zomega)

            do k0=1,nw
               spect(itraj,k0) = zomega(k0)
               timex(k0) = timex(k0)*autime_ps
               write(8,*)itraj,timex(k0),zomega(k0)
            enddo
            call flush(8)
            itraj = itraj + 1
         enddo
      enddo

      stop
      end

      subroutine wavelet(ncts,nw,xinit,xend,timex,zomega)

      implicit real*8 (a-h,o-z)
      parameter (ias=500)
      parameter (freq_bulk=2373.57653)
      dimension z(ias),asm(ias),zo(ias),asmo(ias)
      dimension timex(nw),zomega(nw)
      common/wave/zlamda,sigma,pi,speed
      common/p1/x0,xt,h
      external fmbrak,fmaxim,abswav

      pi = 4.d0*datan(1.d0)
      speed = 2.99792458d+10
      autime=2.418884326505d-17
      x0 = xinit
      xt = xend

c     mother wavelet params lambda and sigma
      zlamda = 1.d0 
      sigma = 2.d0    
c     flb and fub are lower and upper bounds of frequency in cm^-1
      flb_cm = 1800.0
      fub_cm = 3000.0

c     convert freq to atomic units
      flb = flb_cm*speed*autime
      fub = fub_cm*speed*autime

c     h is step size in time series
      h=(xend-xinit)/dble(ncts-1)
      const=(zlamda+dsqrt(zlamda**2 + 1.0/(2.d0*pi**2*sigma**2)))/2.d0
      ccc = const/(speed*autime)

      hb = (xend - xinit)/(nw-1)
      hf = (fub - flb)/ias
      b = xinit

      do 10 it=1,nw

      frq = flb

      do 13 j=1,ias
      a= const/frq
      asm(j) = a
      asmo(j) = ccc/a
      z(j) = abswav(a,b)
      zo(j) = z(j)
      frq = frq + hf
13    continue

      call pikart(ias,z,asm)
 
      a1=asm(ias-1)
      a2=asm(ias)

      call fmbrak(b,a1,a2,a3,fa1,fa2,fa3) 

      call fmaxim(b,a1,a2,a3,amax,brent)

      zomega(it) = const/(speed*autime*amax)
      timex(it) = b

c     if freq. is outside [flb_cm, fub_cm], bracket the maximum around the average freq
      if(zomega(it).lt.flb_cm.or.zomega(it).gt.fub_cm)then
         write(6,*)'freq out of bounds at b=',b
         call  find_max(asmo,zo,f1,f2)
         zomega(it) = (f1+f2)/2.d0

         if((f1+f2/2.d0).eq.0.d0)then
            if(it.eq.1)then
               zomega(it) = freq_bulk
               write(6,*)'freq = 0 at it=1, set freq=',freq_bulk
            else
            write(6,*)'correct freq i-1', zomega(it-1)
            zomega(it) = zomega(it-1)
            endif
         else
            write(6,*)'correct freq', zomega(it)
         endif

         f1=0.0
         f2=0.0
      endif

      b = b + hb

10    continue

69    format(4(f12.9,1x))
      return
      end

      subroutine find_max(x,y,f1,f2)
      implicit real*8(a-h,o-z)
      parameter (ias=500)
      parameter (freq_bulk=2373.57653)
      dimension x(ias),dx(ias-1),y(ias),dy(ias-1),d2y(ias-2),d2x(ias-2)

      dini = -100.0
      xmax = 0.d0
      do i=2,ias
         dy(i-1) = (y(i)-y(i-1))
         dx(i-1) = (x(i) + x(i-1))/2.d0
         if(dy(i-1).lt.0.d0.and.dini.gt.0)then
            xdif = dabs(dx(i-1) - freq_bulk)
            if(xdif.lt.xmax)then
               f1 = x(i-1)
               f2 = x(i)
            endif
            xmax = xdif
         endif
         dini=dy(i-1)
      enddo

      return
      end
      real*8 function abswav(a,b)

      implicit real*8(a-h,o-z)
      common/wave/zlamda,sigma,pi,speed
      parameter(nconf=48790)
      parameter (nw = (nconf-1)/10+1, ncts= (nw-1)*10 + 1)
      common/p1/xinit,xend,h
      external simpsn

      zll = b - 3.d0*dsqrt(2.d0)*sigma*a
      zlu = b + 3.d0*dsqrt(2.d0)*sigma*a
     
      if(zll.le.xinit)then
      ill = 1

      else
      ill = int(zll/h)  
      endif

      if(zlu.ge.xend)then
      iul = ncts
      else
      iul = int(zlu/h) 
      endif 

      m = abs(iul - ill) + 1
      
      call simpsn(a,b,m,ill,iul,h,rslt_r,rslt_i)

      abswav = dsqrt(rslt_r**2 + rslt_i**2)
      
      return
      end


      subroutine simpsn(a,b,num,ill,iul,hh,rslt_r,rslt_i)

      implicit real*8 (a-h, o-z)
      parameter(nconf=48790)
      parameter (nw = (nconf-1)/10+1, ncts= (nw-1)*10 + 1)
      common/wave/zlamda,sigma,pi,speed
      common/traj/tsr,tsi,time
      dimension yr(num),yi(num)
      dimension tsr(ncts),tsi(ncts),time(ncts)
      
      j = ill - 1

      tmp1 = 1.d0/dsqrt(2.d0*pi*sigma*sigma*a)

      do 10 k=1,num

      j = j + 1
      tmp2 = (time(j)-b)/a
      tmp3 = dexp(-tmp2*tmp2/(2.d0*sigma*sigma))
      wr = tmp1*tmp3*dcos(2.d0*pi*zlamda*tmp2)
      wi = tmp1*tmp3*dsin(2.d0*pi*zlamda*tmp2)

      yr(k)= tsr(j)*wr + tsi(j)*wi
      yi(k)= tsi(j)*wr - tsr(j)*wi


10    continue

      rslt_r = 0.d0
      rslt_i = 0.d0
 
      if (mod(num,2).eq.0) then
      n = num-1
      else
      n = num
      end if
 
      rslt_r = yr(1) + yr(n) + 4.0d0 * yr(n-1)
      rslt_i = yi(1) + yi(n) + 4.0d0 * yi(n-1)

      do 20 i = 2, n-2, 2
      rslt_r = rslt_r + 4.0d0 * yr(i) + 2.0d0 * yr(i+1)
      rslt_i = rslt_i + 4.0d0 * yi(i) + 2.0d0 * yi(i+1)
20    continue

      rslt_r = hh * rslt_r / 3.0d0
      rslt_i = hh * rslt_i / 3.0d0
      return
      end
        
      subroutine pikart(n,arr,brr)

      implicit real*8 (a-h,o-z)
      dimension arr(n),brr(n)

      do 12 j=2,n
         a = arr(j)
         b = brr(j)
         do 11 i=j-1,1,-1
             if(arr(i).le.a)goto 10
             arr(i+1) = arr(i)
             brr(i+1) = brr(i)
11       continue
         i=0
10       arr(i+1)=a
         brr(i+1)=b
12    continue 
      return
      end


      subroutine fmbrak(b,ax,bx,cx,fa,fb,fc)
      implicit real*8 (a-h,o-z)
      external abswav
      parameter (GOLD=1.618034d0, GLIMIT=100.d0, TINY=1.d-20)
      fa=-abswav(ax,b)
      fb=-abswav(bx,b)
      if(fb.gt.fa)then
        dum=ax
        ax=bx
        bx=dum
        dum=fb
        fb=fa
        fa=dum
      endif
      cx=bx+GOLD*(bx-ax)
      fc=-abswav(cx,b)
1     if(fb.ge.fc)then
        r=(bx-ax)*(fb-fc)
        q=(bx-cx)*(fb-fa)
        u=bx-((bx-cx)*q-(bx-ax)*r)/(2.d0*sign(max(abs(q-r),TINY),q-r))
        ulim=bx+GLIMIT*(cx-bx)
        if((bx-u)*(u-cx).gt.0.d0)then
          fu=-abswav(u,b)
          if(fu.lt.fc)then
            ax=bx
            fa=fb
            bx=u
            fb=fu
            return
          else if(fu.gt.fb)then
            cx=u
            fc=fu
            return
          endif
          u=cx+GOLD*(cx-bx)
          fu=-abswav(u,b)
        else if((cx-u)*(u-ulim).gt.0.d0)then
          fu=-abswav(u,b)
          if(fu.lt.fc)then
            bx=cx
            cx=u
            u=cx+GOLD*(cx-bx)
            fb=fc
            fc=fu
            fu=-abswav(u,b)
          endif
        else if((u-ulim)*(ulim-cx).ge.0.d0)then
          u=ulim
          fu=-abswav(u,b)
        else
          u=cx+GOLD*(cx-bx)
          fu=-abswav(u,b)
        endif
        ax=bx
        bx=cx
        cx=u
        fa=fb
        fb=fc
        fc=fu
        goto 1
      endif
      return
      end

      subroutine fmaxim(t,ax,bx,cx,xmin,brent)

      implicit real*8 (a-h,o-z)
      external abswav
      parameter (itmax=2000,cgold=.3819660d0,zeps=1.0d-10)
      parameter (tol=1.d-8)
      a=min(ax,cx)
      b=max(ax,cx)
      v=bx
      w=v
      x=v
      e=0.d0
      fx=-abswav(x,t)
      fv=fx
      fw=fx
      do 11 iter=1,ITMAX
        xm=0.5d0*(a+b)
        tol1=tol*abs(x)+ZEPS
        tol2=2.d0*tol1
        if(abs(x-xm).le.(tol2-.5d0*(b-a))) goto 3
        if(abs(e).gt.tol1) then
          r=(x-w)*(fx-fv)
          q=(x-v)*(fx-fw)
          p=(x-v)*q-(x-w)*r
          q=2.d0*(q-r)
          if(q.gt.0.d0) p=-p
          q=abs(q)
          etemp=e
          e=d
         if(abs(p).ge.abs(.5d0*q*etemp).or.p.le.q*(a-x).or.p.ge.q*(b-x)) 
     *goto 1
          d=p/q
          u=x+d
          if(u-a.lt.tol2 .or. b-u.lt.tol2) d=sign(tol1,xm-x)
          goto 2
        endif
1       if(x.ge.xm) then
          e=a-x
        else
          e=b-x
        endif
        d=CGOLD*e
2       if(abs(d).ge.tol1) then
          u=x+d
        else
          u=x+sign(tol1,d)
        endif
        fu=-abswav(u,t)
        if(fu.le.fx) then
          if(u.ge.x) then
            a=x
          else
            b=x
          endif
          v=w
          fv=fw
          w=x
          fw=fx
          x=u
          fx=fu
        else
          if(u.lt.x) then
            a=u
          else
            b=u
          endif
          if(fu.le.fw .or. w.eq.x) then
            v=w
            fv=fw
            w=u
            fw=fu
          else if(fu.le.fv .or. v.eq.x .or. v.eq.w) then
            v=u
            fv=fu
          endif
        endif
11    continue
      stop 'brent exceed maximum iterations'
3     xmin=x
      brent=fx
      return
      end

      subroutine vectors_o2(nconf,nmolew,droh,poh)

      implicit real*8 (a-h,o-z)
      dimension it(62000,200) 
      dimension cx(62000,200),cy(62000,200),cz(62000,200)
      dimension vx(62000,200),vy(62000,200),vz(62000,200)
      dimension snx(62000,73),sny(62000,73),snz(62000,73)
      dimension shx(62000,73,2),shy(62000,73,2),shz(62000,73,2)
      dimension vhx(62000,73,2),vhy(62000,73,2),vhz(62000,73,2)
      dimension vohx(62000,73,2),vohy(62000,73,2),vohz(62000,73,2)
c
      dimension cox(62000,73),coy(62000,73),coz(62000,73)
      dimension chx(62000,73,2),chy(62000,73,2),chz(62000,73,2)
      dimension roh(62000,73,2),voh(62000,73,2)
      dimension droh(nconf,nmolew,2),poh(nconf,nmolew,2)
      dimension bcmx(62000),bcmy(62000),bcmz(62000)

      open (unit=31,file='fort.45')

      mas=16.+2.+2.
      masinv=1./(16.+2.+2.)
      mo=16.
      md=2.
      mhal=14.
      mcar=12.
      zmhal=75

      nbin=500
      delr=0.02
      au2a=0.529177
      boxl=12.418/au2a

      ntotal=nconf
      ntdif=ntotal/2-10
      natom=199
c
      nn=73
      nh=126
      no=nn
c
      zmassbox=1*zmhal+float(nn-1)*mo+float(nh)*md
c
      delt=1./500
      do i=1,ntotal
      do j=1,natom
      read(31,*)it(i,j),cx(i,j),cy(i,j),cz(i,j),vx(i,j),vy(i,j),vz(i,j)
      enddo
      enddo

c     Remove COM motion
      do i=1,ntotal
        bcmx(i)=0.
        bcmy(i)=0.
        bcmz(i)=0.
        do j=1,natom
        if (j.eq.1) then
        bcmx(i)=bcmx(i)+cx(i,j)*mhal
        bcmy(i)=bcmy(i)+cy(i,j)*mhal
        bcmz(i)=bcmz(i)+cz(i,j)*mhal
        endif
        if (j.gt.1) then
        if (j.le.3) then
        bcmx(i)=bcmx(i)+cx(i,j)*mcar
        bcmy(i)=bcmy(i)+cy(i,j)*mcar
        bcmz(i)=bcmz(i)+cz(i,j)*mcar
        endif
        endif
        if (j.ge.4) then
        if (j.le.5) then
        bcmx(i)=bcmx(i)+cx(i,j)*mo
        bcmy(i)=bcmy(i)+cy(i,j)*mo
        bcmz(i)=bcmz(i)+cz(i,j)*mo
        endif
        endif
        if (j.gt.5) then
        if (j.le.10) then
        bcmx(i)=bcmx(i)+cx(i,j)*md
        bcmy(i)=bcmy(i)+cy(i,j)*md
        bcmz(i)=bcmz(i)+cz(i,j)*md
        endif
        endif
        if (j.ge.11) then
        if (j.le.73) then
        bcmx(i)=bcmx(i)+cx(i,j)*mo
        bcmy(i)=bcmy(i)+cy(i,j)*mo
        bcmz(i)=bcmz(i)+cz(i,j)*mo
        endif
        endif
        if (j.gt.73) then
        bcmx(i)=bcmx(i)+cx(i,j)*md
        bcmy(i)=bcmy(i)+cy(i,j)*md
        bcmz(i)=bcmz(i)+cz(i,j)*md
        endif
        enddo
      enddo

      do i=1,ntotal
        do j=1,natom
        cx(i,j)=cx(i,j)-bcmx(i)/zmassbox
        cy(i,j)=cy(i,j)-bcmy(i)/zmassbox
        cz(i,j)=cz(i,j)-bcmz(i)/zmassbox
        enddo
      enddo

      do i=1,ntotal
        cox(i,1)=cx(i,1)
        coy(i,1)=cy(i,1)
        coz(i,1)=cz(i,1)
c
        cox(i,2)=cx(i,2)
        coy(i,2)=cy(i,2)
        coz(i,2)=cz(i,2)
c
        cox(i,3)=cx(i,3)
        coy(i,3)=cy(i,3)
        coz(i,3)=cz(i,3)
c
        cox(i,4)=cx(i,4)
        coy(i,4)=cy(i,4)
        coz(i,4)=cz(i,4)
c
        cox(i,5)=cx(i,5)
        coy(i,5)=cy(i,5)
        coz(i,5)=cz(i,5)
c
        cox(i,6)=cx(i,6)
        coy(i,6)=cy(i,6)
        coz(i,6)=cz(i,6)
c
        cox(i,7)=cx(i,7)
        coy(i,7)=cy(i,7)
        coz(i,7)=cz(i,7)
c
        cox(i,8)=cx(i,8)
        coy(i,8)=cy(i,8)
        coz(i,8)=cz(i,8)
c
        cox(i,9)=cx(i,9)
        coy(i,9)=cy(i,9)
        coz(i,9)=cz(i,9)
c
        cox(i,10)=cx(i,10)
        coy(i,10)=cy(i,10)
        coz(i,10)=cz(i,10)

        do1x=cox(i,1)
        do1y=coy(i,1)
        do1z=coz(i,1)
        do1x=do1x-boxl*anint(do1x/boxl)
        do1y=do1y-boxl*anint(do1y/boxl)
        do1z=do1z-boxl*anint(do1z/boxl)
        cox(i,1)=do1x
        coy(i,1)=do1y
        coz(i,1)=do1z
c
        do2x=cox(i,2)
        do2y=coy(i,2)
        do2z=coz(i,2)
        do2x=do2x-boxl*anint(do2x/boxl)
        do2y=do2y-boxl*anint(do2y/boxl)
        do2z=do2z-boxl*anint(do2z/boxl)
        cox(i,2)=do2x
        coy(i,2)=do2y
        coz(i,2)=do2z
c
        do3x=cox(i,3)
        do3y=coy(i,3)
        do3z=coz(i,3)
        do3x=do3x-boxl*anint(do3x/boxl)
        do3y=do3y-boxl*anint(do3y/boxl)
        do3z=do3z-boxl*anint(do3z/boxl)
        cox(i,3)=do3x
        coy(i,3)=do3y
        coz(i,3)=do3z
c
        do4x=cox(i,4)
        do4y=coy(i,4)
        do4z=coz(i,4)
        do4x=do1x-boxl*anint(do4x/boxl)
        do4y=do1y-boxl*anint(do4y/boxl)
        do4z=do1z-boxl*anint(do4z/boxl)
        cox(i,4)=do4x
        coy(i,4)=do4y
        coz(i,4)=do4z
c
        do5x=cox(i,5)
        do5y=coy(i,5)
        do5z=coz(i,5)
        do5x=do5x-boxl*anint(do5x/boxl)
        do5y=do5y-boxl*anint(do5y/boxl)
        do5z=do5z-boxl*anint(do5z/boxl)
        cox(i,5)=do5x
        coy(i,5)=do5y
        coz(i,5)=do5z
c
        do6x=cox(i,6)
        do6y=coy(i,6)
        do6z=coz(i,6)
        do6x=do6x-boxl*anint(do6x/boxl)
        do6y=do6y-boxl*anint(do6y/boxl)
        do6z=do6z-boxl*anint(do6z/boxl)
        cox(i,6)=do6x
        coy(i,6)=do6y
        coz(i,6)=do6z
c
        do7x=cox(i,7)
        do7y=coy(i,7)
        do7z=coz(i,7)
        do7x=do7x-boxl*anint(do7x/boxl)
        do7y=do7y-boxl*anint(do7y/boxl)
        do7z=do7z-boxl*anint(do7z/boxl)
        cox(i,7)=do7x
        coy(i,7)=do7y
        coz(i,7)=do7z
c
        do8x=cox(i,8)
        do8y=coy(i,8)
        do8z=coz(i,8)
        do8x=do8x-boxl*anint(do8x/boxl)
        do8y=do8y-boxl*anint(do8y/boxl)
        do8z=do8z-boxl*anint(do8z/boxl)
        cox(i,8)=do8x
        coy(i,8)=do8y
        coz(i,8)=do8z
c
        do9x=cox(i,9)
        do9y=coy(i,9)
        do9z=coz(i,9)
        do9x=do9x-boxl*anint(do9x/boxl)
        do9y=do9y-boxl*anint(do9y/boxl)
        do9z=do9z-boxl*anint(do9z/boxl)
        cox(i,9)=do9x
        coy(i,9)=do9y
        coz(i,9)=do9z
c
        do10x=cox(i,10)
        do10y=coy(i,10)
        do10z=coz(i,10)
        do10x=do10x-boxl*anint(do10x/boxl)
        do10y=do10y-boxl*anint(do10y/boxl)
        do10z=do10z-boxl*anint(do10z/boxl)
        cox(i,10)=do10x
        coy(i,10)=do10y
        coz(i,10)=do10z
      enddo

      do i=1,ntotal
        do j=11,no
        cox(i,j)=cx(i,j)
        coy(i,j)=cy(i,j)
        coz(i,j)=cz(i,j)
c
        do11x=cox(i,j)
        do11y=coy(i,j)
        do11z=coz(i,j)
        do11x=do11x-boxl*anint(do11x/boxl)
        do11y=do11y-boxl*anint(do11y/boxl)
        do11z=do11z-boxl*anint(do11z/boxl)
c
        cox(i,j)=do11x
        coy(i,j)=do11y
        coz(i,j)=do11z
c
        chx(i,j,1)=cx(i,no+2*(j-11)+1)
        chy(i,j,1)=cy(i,no+2*(j-11)+1)
        chz(i,j,1)=cz(i,no+2*(j-11)+1)
c
        vhx(i,j,1)=vx(i,no+2*(j-11)+1)
        vhy(i,j,1)=vy(i,no+2*(j-11)+1)
        vhz(i,j,1)=vz(i,no+2*(j-11)+1)
c
        chx(i,j,2)=cx(i,no+2*(j-11)+2)
        chy(i,j,2)=cy(i,no+2*(j-11)+2)
        chz(i,j,2)=cz(i,no+2*(j-11)+2)
c
        vhx(i,j,2)=vx(i,no+2*(j-11)+2)
        vhy(i,j,2)=vy(i,no+2*(j-11)+2)
        vhz(i,j,2)=vz(i,no+2*(j-11)+2)
c
        dh1x=chx(i,j,1)-cox(i,j)
        dh1y=chy(i,j,1)-coy(i,j)
        dh1z=chz(i,j,1)-coz(i,j)
c
        dh2x=chx(i,j,2)-cox(i,j)
        dh2y=chy(i,j,2)-coy(i,j)
        dh2z=chz(i,j,2)-coz(i,j)
c
        dh1x=dh1x-boxl*anint(dh1x/boxl)
        dh1y=dh1y-boxl*anint(dh1y/boxl)
        dh1z=dh1z-boxl*anint(dh1z/boxl)
c
        dh2x=dh2x-boxl*anint(dh2x/boxl)
        dh2y=dh2y-boxl*anint(dh2y/boxl)
        dh2z=dh2z-boxl*anint(dh2z/boxl)
c
        chx(i,j,1)=cox(i,j)+dh1x
        chy(i,j,1)=coy(i,j)+dh1y
        chz(i,j,1)=coz(i,j)+dh1z
c
        chx(i,j,2)=cox(i,j)+dh2x
        chy(i,j,2)=coy(i,j)+dh2y
        chz(i,j,2)=coz(i,j)+dh2z
        enddo
      enddo

c     Calculate site vectors
      sum1=0.
      sum2=0.
      do 14 i=1,ntotal
        do 15 j=11,nn
        snx(i,j)=cox(i,j)-cox(i,j)
        shx(i,j,1)=chx(i,j,1)-cox(i,j)
        shx(i,j,2)=chx(i,j,2)-cox(i,j)
c
        sny(i,j)=coy(i,j)-coy(i,j)
        shy(i,j,1)=chy(i,j,1)-coy(i,j)
        shy(i,j,2)=chy(i,j,2)-coy(i,j)
c
        snz(i,j)=coz(i,j)-coz(i,j)
        shz(i,j,1)=chz(i,j,1)-coz(i,j)
        shz(i,j,2)=chz(i,j,2)-coz(i,j)

        sum10=sqrt(shx(i,j,1)**2+shy(i,j,1)**2+
     x             shz(i,j,1)**2)
        sum20=sqrt(shx(i,j,2)**2+shy(i,j,2)**2+
     x             shz(i,j,2)**2)
        sum1=sum1+sum10
        sum2=sum2+sum20
15      continue
14    continue

c     rohav1 and rohav2 are average O-H distances of the two O-H bonds
      rohav1=sum1/float((nn-10)*ntotal)
      rohav2=sum2/float((nn-10)*ntotal)
      write(108,*)rohav1,rohav2

      do i=1,ntotal
        do j=11,nn
        roh(i,j,1)=sqrt(shx(i,j,1)**2+shy(i,j,1)**2+
     x              shz(i,j,1)**2)
        roh(i,j,2)=sqrt(shx(i,j,2)**2+shy(i,j,2)**2+
     x              shz(i,j,2)**2)
c
        droh(i,j,1)=roh(i,j,1)-rohav1
        droh(i,j,2)=roh(i,j,2)-rohav2
        enddo
      enddo

c     amu is reduced mass of O-H pair
      amu=(1840*2.*1840*16.)/(1840*2.+1840*16.)

      do i=1,ntotal
        do j=11,nn
c       calculate relative velocities of first H w.r.t Oxygen
        vohx(i,j,1)=vhx(i,j,1)-vx(i,j)
        vohy(i,j,1)=vhy(i,j,1)-vy(i,j)
        vohz(i,j,1)=vhz(i,j,1)-vz(i,j)
c
c       Find the projection of relative velocity along O-H bond
        voh(i,j,1)=(vohx(i,j,1)*shx(i,j,1)
     x             +vohy(i,j,1)*shy(i,j,1)
     x             +vohz(i,j,1)*shz(i,j,1))/roh(i,j,1)
c
c       calculate relative velocities of second H w.r.t Oxygen
        vohx(i,j,2)=vhx(i,j,2)-vx(i,j)
        vohy(i,j,2)=vhy(i,j,2)-vy(i,j)
        vohz(i,j,2)=vhz(i,j,2)-vz(i,j)
c
c       Find the projection of relative velocity along O-H bond
        voh(i,j,2)=(vohx(i,j,2)*shx(i,j,2)
     x             +vohy(i,j,2)*shy(i,j,2)
     x             +vohz(i,j,2)*shz(i,j,2))/roh(i,j,2)
c
c       Multiply relative velocities along OH-bond by reduced mass
        poh(i,j,1)=amu*voh(i,j,1)
        poh(i,j,2)=amu*voh(i,j,2)
        enddo
      enddo

      return
      end
      
