c ==============================================================================
c Continuous & Intermittent Hydration-Shell Residence Dynamics S_R(t)
c Formalism: Impey-Madden-McDonald with t* = 2.0 ps recrossing allowance
c System: Aqueous Zwitterionic Glycine-d5 (+D3N-CD2-COO-) in 63 D2O (199 atoms)
c Atom Ordering in fort.55 (1-based):
c   1: N | 2-3: C | 4-5: O(COO-) | 6-8: D(ND3+) | 9-10: D(CD2) | 11-73: Ow | 74-199: Dw
c
c HOW TO RUN FOR EACH SOLVATION SHELL (change only j_start, j_end, rcut_res):
c   1. Carboxylate (-COO-) : j_start = 4, j_end = 5,  rcut_res = 3.35  (O...Ow)
c   2. Ammonium    (-ND3+) : j_start = 6, j_end = 8,  rcut_res = 2.45  (D...Ow)
c   3. Methylene   (-CD2-) : j_start = 9, j_end = 10, rcut_res = 4.20  (D...Ow)
c   * Bulk D2O (j = 11..73) is computed simultaneously in unit=53 (col 3: avau1w)
c ==============================================================================

	dimension it(41000,200)
	dimension cx(41000,200),cy(41000,200),cz(41000,200)
	dimension vx(41000,200),vy(41000,200),vz(41000,200)
        dimension cmx(41000,73),cmy(41000,73),cmz(41000,73)
        dimension cmx1(41000),cmy1(41000),cmz1(41000)
        dimension sox(41000,73),soy(41000,73),soz(41000,73)
        dimension shx(41000,73,2),shy(41000,73,2),shz(41000,73,2)
        dimension cox(41000,73),coy(41000,73),coz(41000,73)
        dimension chx(41000,73,2),chy(41000,73,2),chz(41000,73,2)
	dimension doh(200,200),hb(200,200)     
	dimension count(41000)  
        dimension bcmx(41000),bcmy(41000),bcmz(41000)
c
        dimension h(25000,73,73)
        dimension h1(25000,73,73)
        dimension hu(25000,73,73)
        dimension avau1hal(41000),avau2hal(41000)
        dimension avau1w(41000),avau2w(41000)
        dimension an(41000)
c
        real mas,masinv,mo,md,switch,mhal,massbox
        real rcut_res,rcut_wat
        integer j_start,j_end
	logical image

c       --- User-adjustable solvation shell parameters (default: -COO-) ---
        j_start  = 4
        j_end    = 5
        rcut_res = 3.35
        rcut_wat = 3.35

	open (unit=51,file='TRAJECTORY_TOT_50')
        open (unit=53,file='res_2ps_zgly_coo.dat')
        open (unit=54,file='res_int_zgly_coo.dat')
c	
	switch=0.
	
        boxl=12.418
        au2a=0.529177
c
        mas=16.+2.+2.
        masinv=1./(16.+2.+2.)
        mo=16.
        md=2.
        mcar=12.0
        mhyd=2.0
        moxyp=16.       
        mn=14.

        ncar=2
        nn=1
        nhyd=5
        noxyp=2
        noxy=63
        nh=126
        no=73
c
        ni1=ncar+nhyd+nn+1
c
       massbox=float(ncar)*mcar+float(nn)*mn+float(noxyp)*mo+float(nhyd)*mhyd
     x      +(float(noxy)*mo)+float(nh)*md

        n2ps=2000/(0.12094*50.)
c
	no=73
	nh=126
c
        do i=1,20000
        avau1hal(i)=0.
        avau2hal(i)=0.
        avau1w(i)=0.
        avau2w(i)=0.
        enddo
c
        do i=1,20000
        do j=1,73
        do k=1,73
        h(i,j,k)=0.
        h1(i,j,k)=0.
        hu(i,j,k)=0.
        enddo
        enddo
        enddo
c
	nbin=400
	delr=0.02
	boxl=12.418
	au2a=0.529177
c
c       Set ntotal=60000/5. (12000 frames) for full 74 ps, or 30000/5 for 36.3 ps
	ntotal=60000/5.
	nrt=ntotal/2-10
	ntdif=ntotal/2-10
	natom=199
c
	do i=1,ntotal
	do j=1,natom
	read(51,*)it(i,j),cx(i,j),cy(i,j),cz(i,j),vx(i,j),vy(i,j),vz(i,j)
	enddo
	enddo
c
c       Change to Angstrom units
        do 10 i=1,ntotal
        do 11 j=1,natom
        cx(i,j)=cx(i,j)*au2a
        cy(i,j)=cy(i,j)*au2a
        cz(i,j)=cz(i,j)*au2a
11      continue
10      continue
c
c       Remove COM motion
        do i=1,ntotal
        bcmx(i)=0.
        bcmy(i)=0.
        bcmz(i)=0.
        do j=1,natom
        if (j.eq.1) then
        bcmx(i)=bcmx(i)+cx(i,j)*mn
        bcmy(i)=bcmy(i)+cy(i,j)*mn
        bcmz(i)=bcmz(i)+cz(i,j)*mn
        endif

        if (j.gt.1) then
        if (j.le.3) then
        bcmx(i)=bcmx(i)+cx(i,j)*mcar
        bcmy(i)=bcmy(i)+cy(i,j)*mcar
        bcmz(i)=bcmz(i)+cz(i,j)*mcar
        endif
        endif

        if (j.gt.3) then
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
        if (j.gt.10) then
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
	do 100 i=1,ntotal
c
	ncord=0
	ncordh=0
c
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
c
	do j=11,no
c
        do k=no+2*(j-11)+1,natom
c
        dox=cx(i,k)-cx(i,j)
        doy=cy(i,k)-cy(i,j)
        doz=cz(i,k)-cz(i,j)
c
        dox=dox-boxl*anint(dox/boxl)
        doy=doy-boxl*anint(doy/boxl)
        doz=doz-boxl*anint(doz/boxl)
        doh(j,k)=sqrt(dox**2+doy**2+doz**2)
        enddo
        do l=1,nh-2*(j-11)
        do k=no+2*(j-11)+1,natom-1
        if (doh(j,k).le.doh(j,k+1)) then 
        go to 20
        else
        toh=doh(j,k)
        tx=cx(i,k)
        ty=cy(i,k)
        tz=cz(i,k)
c
        doh(j,k)=doh(j,k+1)
        cx(i,k)=cx(i,k+1)
        cy(i,k)=cy(i,k+1)
        cz(i,k)=cz(i,k+1)
c
        doh(j,k+1)=toh
        cx(i,k+1)=tx
        cy(i,k+1)=ty
        cz(i,k+1)=tz
        endif
20      continue
        enddo
        enddo
	cox(i,j)=cx(i,j)
	coy(i,j)=cy(i,j)
	coz(i,j)=cz(i,j)
c
	chx(i,j,1)=cx(i,no+2*(j-11)+1)
	chy(i,j,1)=cy(i,no+2*(j-11)+1)
	chz(i,j,1)=cz(i,no+2*(j-11)+1)
c
	chx(i,j,2)=cx(i,no+2*(j-11)+2)
	chy(i,j,2)=cy(i,no+2*(j-11)+2)
	chz(i,j,2)=cz(i,no+2*(j-11)+2)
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
c
c       Calculate centre-of-mass coordinates
        do 13 j=1,no
        if (j.le.10) then
        cmx(i,j)=(cx(i,1)*mn+cx(i,2)*mcar+cx(i,3)*mcar+cx(i,4)*mo+
     X  cx(i,5)*mo+cx(i,6)*md+cx(i,7)*md+cx(i,8)*md+cx(i,9)*md+
     X  cx(i,10)*md)/75.0

        cmy(i,j)=(cy(i,1)*mn+cy(i,2)*mcar+cy(i,3)*mcar+cy(i,4)*mo+
     X  cy(i,5)*mo+cy(i,6)*md+cy(i,7)*md+cy(i,8)*md+cy(i,9)*md+
     X  cy(i,10)*md)/75.0

        cmz(i,j)=(cz(i,1)*mn+cz(i,2)*mcar+cz(i,3)*mcar+cz(i,4)*mo+
     X  cz(i,5)*mo+cz(i,6)*md+cz(i,7)*md+cz(i,8)*md+cz(i,9)*md+
     X  cz(i,10)*md)/75.0
        endif
                                                                                            
	if (j.gt.10) then
	cmx(i,j)=(cox(i,j)*mo+chx(i,j,1)*md+chx(i,j,2)*md)
     x           *masinv
        cmy(i,j)=(coy(i,j)*mo+chy(i,j,1)*md+chy(i,j,2)*md)
     x           *masinv
        cmz(i,j)=(coz(i,j)*mo+chz(i,j,1)*md+chz(i,j,2)*md)
     x           *masinv
	endif
13	continue
c
c       Calculate site vectors
        do 15 j=1,no
        if (j.le.10) then
        sox(i,j)=cox(i,j)-cmx(i,j)
        soy(i,j)=coy(i,j)-cmy(i,j)
        soz(i,j)=coz(i,j)-cmz(i,j)
        else
                                                                                                    
        sox(i,j)=cox(i,j)-cmx(i,j)
        shx(i,j,1)=chx(i,j,1)-cmx(i,j)
        shx(i,j,2)=chx(i,j,2)-cmx(i,j)
c
        soy(i,j)=coy(i,j)-cmy(i,j)
        shy(i,j,1)=chy(i,j,1)-cmy(i,j)
        shy(i,j,2)=chy(i,j,2)-cmy(i,j)
c
        soz(i,j)=coz(i,j)-cmz(i,j)
        shz(i,j,1)=chz(i,j,1)-cmz(i,j)
        shz(i,j,2)=chz(i,j,2)-cmz(i,j)
        endif
15      continue
C
	do 200 j=1,no
c
	if (j.eq.no) go to 1000
c	Calculate intermolecular correlations
	do 300 k=j+10,no
	hb(j,k)=0.
	h(i,j,k)=0.
c
c       calculate intermolecular COM distances
        dmx=cmx(i,k)-cmx(i,j)
        dmy=cmy(i,k)-cmy(i,j)
        dmz=cmz(i,k)-cmz(i,j)
c
c       Apply periodic boundary condition w.r.t. centre-of mass coordinates
        dmx=dmx-boxl*anint(dmx/boxl)
        dmy=dmy-boxl*anint(dmy/boxl)
        dmz=dmz-boxl*anint(dmz/boxl)
c
	rmx=dmx
	rmy=dmy
	rmz=dmz
c
c	Calculate O-O / site-Ow correlation
        roox=rmx+sox(i,k)-sox(i,j)
        rooy=rmy+soy(i,k)-soy(i,j)
        rooz=rmz+soz(i,k)-soz(i,j)
        roo=sqrt(roox**2+rooy**2+rooz**2)
c
c	Calculate intermolecular O-H correlation
	do m=1,2	
        rohx=rmx+shx(i,k,m)-sox(i,j)
        rohy=rmy+shy(i,k,m)-soy(i,j)
        rohz=rmz+shz(i,k,m)-soz(i,j)
        roh=sqrt(rohx**2+rohy**2+rohz**2)
	if (j.ge.j_start.and.j.le.j_end) then 
	if (roo.le.rcut_res) then
	h(i,j,k)=1.
	endif
        endif
	if (j.gt.10.and.roo.le.rcut_wat) then
	h(i,j,k)=1.
	endif
	enddo
c
	if (j.gt.10) then
	do n=1,2	
        rohx=rmx+sox(i,k)-shx(i,j,n)
        rohy=rmy+soy(i,k)-shy(i,j,n)
        rohz=rmz+soz(i,k)-shz(i,j,n)
        roh=sqrt(rohx**2+rohy**2+rohz**2)
	if (roo.le.rcut_wat) then
	h(i,j,k)=1.
	endif
	enddo
	endif
C
300	continue	
1000	continue
200	continue	
100	continue
c
        do 1100 i=1,ntotal
        do 400 k=1,ntdif
        if (i+k.le.ntotal-n2ps) then
        dm1w=0.
        dm2w=0.
        dm1hal=0.
        dm2hal=0.
c
        do 500 j=1,no-1
        do 600 m=j+10,no
        an(k)=an(k)+1.
c
	if (j.ge.j_start.and.j.le.j_end) then
        dm2hal=dm2hal+h(i,j,m)*h(i+k-1,j,m)
	else
        dm2w=dm2w+h(i,j,m)*h(i+k-1,j,m)
	endif
c
        if (h(i+k-1,j,m).eq.1) then
	hu(i+k-1,j,m)=1.
	else
	hu(i+k-1,j,m)=0.
	endif

       if (h(i+k-1,j,m).eq.0) then
       do kk=i+k-1,i+k-1+n2ps
       if (h(kk,j,m).eq.1) then
       hu(i+k-1,j,m)=1.
       endif
       enddo
       endif
c
	if (k.eq.1) then
	h1(i+k-1,j,m)=hu(i+k-1,j,m)
	else	
	h1(i+k-1,j,m)=h1(i+k-2,j,m)*hu(i+k-1,j,m)
	endif
c
	if (j.ge.j_start.and.j.le.j_end) then
        dm1hal=dm1hal+h(i,j,m)*h1(i+k-1,j,m)
	else
        dm1w=dm1w+h(i,j,m)*h1(i+k-1,j,m)
	endif
c
600     continue        
500     continue
        avau1hal(k)=avau1hal(k)+dm1hal
        avau2hal(k)=avau2hal(k)+dm2hal
        avau1w(k)=avau1w(k)+dm1w
        avau2w(k)=avau2w(k)+dm2w
	endif
c
400     continue
1100    continue
c
        do k=1,ntdif
        avau1hal(k)=avau1hal(k)/an(k)
        avau2hal(k)=avau2hal(k)/an(k)
        avau1w(k)=avau1w(k)/an(k)
        avau2w(k)=avau2w(k)/an(k)
        enddo
c
        avau10hal=avau1hal(1)
        avau20hal=avau2hal(1)
        avau10w=avau1w(1)
        avau20w=avau2w(1)
c
        do k=1,ntdif
        avau1hal(k)=avau1hal(k)/avau10hal
        avau2hal(k)=avau2hal(k)/avau20hal
        avau1w(k)=avau1w(k)/avau10w
        avau2w(k)=avau2w(k)/avau20w
        enddo
c
        do k=1,ntdif
        time=float(k)*5.*10.*0.12094/1000.
        write(53,222)time,avau1hal(k),avau1w(k)
        write(54,222)time,avau2hal(k),avau2w(k)
222     format(2x,3f14.9)
        enddo

        stop
        end

