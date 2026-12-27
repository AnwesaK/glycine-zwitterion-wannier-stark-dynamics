c ==============================================================================
c Continuous Hydrogen-Bond Survival Dynamics S_HB(t)
c System: Aqueous Zwitterionic Glycine-d5 (+D3N-CD2-COO-) in 63 D2O (199 atoms)
c Atom Ordering in TRAJECTORY_TOT_50 (1-based):
c   1: N | 2-3: C | 4-5: O(COO-) | 6-8: D(ND3+) | 9-10: D(CD2) | 11-73: Ow | 74-199: Dw
c
c NOTE ON WEAK HYDROGEN-BOND CRITERION:
c   Because interfacial hydration shells contain weak and bifurcated H-bonds,
c   a distance-only geometric cutoff (X...Ow / Ow...Dw, without an angular filter)
c   is applied.
c
c HOW TO RUN FOR EACH SOLVATION SHELL (change only j_start, j_end, rcut_solute):
c   1. Carboxylate (-COO-) : j_start = 4, j_end = 5,  rcut_solute = 3.35  (O...Ow)
c   2. Ammonium    (-ND3+) : j_start = 6, j_end = 8,  rcut_solute = 2.45  (D...Ow)
c   3. Methylene   (-CD2-) : j_start = 9, j_end = 10, rcut_solute = 4.20  (D...Ow)
c   * Bulk D2O (j = 11..73) is computed simultaneously in unit=55 (Ow...Ow <= 3.35, Ow...Dw <= 2.45)
c ==============================================================================

	dimension it(49000,200)
	dimension cx(49000,200),cy(49000,200),cz(49000,200)
	dimension vx(49000,200),vy(49000,200),vz(49000,200)
        dimension cmx(35000,200),cmy(35000,200),cmz(35000,200)
        dimension cmx1(35000),cmy1(35000),cmz1(35000)
        dimension sox(35000,200),soy(35000,200),soz(35000,200)
        dimension shx(35000,73,2),shy(35000,73,2),shz(35000,73,2)
        dimension cox(35000,73),coy(35000,73),coz(35000,73)
        dimension chx(35000,73,2),chy(35000,73,2),chz(35000,73,2)
	dimension doh(200,200),hb(200,200)     
	dimension count(35000)  
        dimension bcmx(35000),bcmy(35000),bcmz(35000)
c
        dimension h(35000,73,73)
        dimension h1(35000,73,73)
        dimension avau1hal(35000),avau2hal(35000)
        dimension avau1w(35000),avau2w(35000)
        dimension an(35000)
c
        real mas,masinv,mo,md,switch,mhyd,massbox,mcar,moxyp,mn
        real rcut_solute,rcut_wat_oo,rcut_wat_oh
        integer j_start,j_end
	logical image

c       --- User-adjustable solvation shell parameters (default: -COO-) ---
        j_start     = 4
        j_end       = 5
        rcut_solute = 3.35
        rcut_wat_oo = 3.35
        rcut_wat_oh = 2.45

	open (unit=51,file='TRAJECTORY_TOT_50')
        open (unit=53,file='zgly_hb_solv.dat')
        open (unit=55,file='zgly_hb_wat.dat')
c
        boxl=12.418
        au2a=0.529177
c
c       Set ntotal to exact frame count of TRAJECTORY_TOT_50 (e.g., 12240 for 74 ps)
        ntotal=8000/5.
        nrt=ntotal/2-10
        ntdif=ntotal/2-10
        natom=199
c
	sumcord=0.
	sumcordh=0.
        mas=16.+2.+2.
        masinv=1./(16.+2.+2.)
        mo=16.
        md=2.
	mcar=12.0
	mhyd=2.0
	moxyp=16.	
	mn=14.
c
	ncar=2
	nn=1
	nhyd=5
	noxyp=2
	noxy=63
	nh=126
	no=73

	ni1=ncar+nhyd+nn+1
c
	massbox=float(ncar)*mcar+float(nn)*mn+float(noxyp)*mo+float(nhyd)*mhyd+
     x          (float(noxy)*mo)+float(nh)*md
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
        enddo
        enddo
        enddo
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
c
        do i=1,ntotal
        do j=1,natom
        cx(i,j)=cx(i,j)-bcmx(i)/massbox
        cy(i,j)=cy(i,j)-bcmy(i)/massbox
        cz(i,j)=cz(i,j)-bcmz(i)/massbox
        enddo
        enddo

	do 100 i=1,ntotal
c
	ncord=0
	ncordh=0
c
	do j=11,no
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
c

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
c
	enddo
c

c       Calculate centre-of-mass coordinates
        do 13 j=1,no
        if(j.le.10)then 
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
c	connected and not connected ( O---H)

        do 15 j=1,no

	if (j.le.10) then
        sox(i,j)=cx(i,j)-cmx(i,j)
        soy(i,j)=cy(i,j)-cmy(i,j)
        soz(i,j)=cz(i,j)-cmz(i,j)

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
	do 300 k=j+1,no
	if (k.gt.10) then
	hb(j,k)=0.

c       calculate intermolecular COM  distances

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
c
	if (j.ge.j_start.and.j.le.j_end) then
        if (roo.le.rcut_solute) then
	h(i,j,k)=1.
	endif
	endif
c
        if (j.gt.10) then
	if (roo.le.rcut_wat_oo) then
	h(i,j,k)=1.
	endif
	endif

	enddo
c
	if (j.gt.10) then
	do n=1,2	
        rohx=rmx+sox(i,k)-shx(i,j,n)
        rohy=rmy+soy(i,k)-shy(i,j,n)
        rohz=rmz+soz(i,k)-shz(i,j,n)
        roh=sqrt(rohx**2+rohy**2+rohz**2)
	if (roh.le.rcut_wat_oh) then
	h(i,j,k)=1.
	endif
	enddo
	endif
C
	endif
300	continue	
1000	continue
200	continue	
100	continue
c

        do 1100 i=1,ntotal-ntdif
        do 400 k=1,ntdif

        if (i+k.le.ntotal) then

        dm1w=0.
        dm2w=0.
        dm1hal=0.
        dm2hal=0.
c
        do 500 j=1,no
        do 600 m=j+10,no
        an(k)=an(k)+1.
c
	if (m.gt.10) then
	if (k.eq.1) then
	h1(i+k-1,j,m)=h(i+k-1,j,m)
	else	
	h1(i+k-1,j,m)=h1(i+k-2,j,m)*h(i+k-1,j,m)
	endif

	if (j.ge.j_start.and.j.le.j_end) then
c	SHB
        dm1hal=dm1hal+h(i,j,m)*h1(i+k-1,j,m)
	else
	if (j.ge.11.and.j.le.73) then
        dm1w=dm1w+h(i,j,m)*h1(i+k-1,j,m)
	endif
	endif
c
	if (j.ge.j_start.and.j.le.j_end) then
c	CHB
        dm2hal=dm2hal+h(i,j,m)*h1(i+k-1,j,m)
	else
	if (j.ge.11.and.j.le.73) then
        dm2w=dm2w+h(i,j,m)*h1(i+k-1,j,m)
	endif
	endif

	endif
600     continue        
500     continue
        avau1hal(k)=avau1hal(k)+dm1hal
        avau2hal(k)=avau2hal(k)+dm2hal
        avau1w(k)=avau1w(k)+dm1w
        avau2w(k)=avau2w(k)+dm2w
c
        endif
400     continue
1100    continue
c
        do k=1,ntdif
        avau1hal(k)=avau1hal(k)/an(k)
        avau2hal(k)=avau2hal(k)/an(k)
        avau1w(k)=avau1w(k)/an(k)
        avau2w(k)=avau2w(k)/an(k)
        enddo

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
c time step=5AU(0.0241*5 fs), each 10step me write
        do k=1,ntdif
        time=float(k)*10.*5.*(0.02418*5.)/1000.
        write(53,222)time,avau1hal(k),avau2hal(k)
        write(55,222)time,avau1w(k),avau2w(k)
222     format(2x,3f14.9)
        enddo

        stop
        end

