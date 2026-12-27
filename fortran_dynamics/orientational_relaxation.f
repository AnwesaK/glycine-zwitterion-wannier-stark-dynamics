c ==============================================================================
c Dipole-Axis Orientational Time-Correlation Functions C_l^1(t) and C_l^2(t)
c System: Aqueous Zwitterionic Glycine-d5 (+D3N-CD2-COO-) in 63 D2O (199 atoms)
c Atom Ordering in TRAJECTORY_TOT_50 (1-based):
c   1: N | 2: C(CH2) | 3: C(COO) | 4-5: O(COO-) | 6-8: D(ND3+) | 9-10: D(CD2)
c   11-73: Ow | 74-199: Dw
c
c HOW TO RUN FOR EACH SOLVATION SHELL (change only k_start, k_end, rcut_shell):
c   1. Carboxylate (-COO-) : k_start = 4, k_end = 5,  rcut_shell = 3.35  (O...Ow)
c   2. Ammonium    (-ND3+) : k_start = 6, k_end = 8,  rcut_shell = 2.45  (D...Ow)
c   3. Methylene   (-CD2-) : k_start = 9, k_end = 10, rcut_shell = 4.20  (D...Ow)
c   4. Bulk D2O (outside)  : k_start = 2, k_end = 2,  rcut_shell = 4.85  (C_alpha...Ow > 4.85 A)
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
	dimension rio(41000,200)
	dimension count(41000)  
        dimension bcmx(41000),bcmy(41000),bcmz(41000)
c
        dimension h(35000,73,73)
        dimension h1(35000,73,73)
        dimension avaus1(41000),avaus2(41000)
        dimension avauw1(41000),avauw2(41000)
c
        dimension ans(41000),anw(41000),an(41000)
        dimension edmx(41000,73),edmy(41000,73),edmz(41000,73)
        real mas,masinv,mo,md,switch,mhal,massbox
        real rcut_shell,r_min,r_pair
        integer k_start,k_end
	logical image

c       --- User-adjustable solvation shell parameters (default: -COO-) ---
        k_start    = 4
        k_end      = 5
        rcut_shell = 3.35

	open (unit=51,file='TRAJECTORY_TOT_50')
        open (unit=53,file='ori1_mu_gly+_zwt.dat')
        open (unit=54,file='ori2_mu_gly+_zwt.dat')
c	
        boxl=12.418
        au2a=0.529177
c
        ntotal=60000/5.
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
        massbox=float(ncar)*mcar+float(nn)*mn+float(noxyp)*mo
     x          +(float(nhyd)*mhyd)+float(noxy)*mo+float(nh)*md
c
        do i=1,21000
        avaus1(i)=0.
        avaus2(i)=0.
        avauw1(i)=0.
        avauw2(i)=0.
        an(i)=0.
        anw(i)=0.
        ans(i)=0.
        enddo
c
        do i=1,25000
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

        do i=1,ntotal
        do j=1,natom
        cx(i,j)=cx(i,j)-bcmx(i)/massbox
        cy(i,j)=cy(i,j)-bcmy(i)/massbox
        cz(i,j)=cz(i,j)-bcmz(i)/massbox
        enddo
        enddo

c       Unwrap intramolecular O-D bonds via minimum image & compute COM coordinates
	do 12 i=1,ntotal
        cmx1(i)=(cx(i,1)*mn+cx(i,2)*mcar+cx(i,3)*mcar+cx(i,4)*mo+
     X  cx(i,5)*mo+cx(i,6)*md+cx(i,7)*md+cx(i,8)*md+cx(i,9)*md+
     X  cx(i,10)*md)/75.0

        cmy1(i)=(cy(i,1)*mn+cy(i,2)*mcar+cy(i,3)*mcar+cy(i,4)*mo+
     X  cy(i,5)*mo+cy(i,6)*md+cy(i,7)*md+cy(i,8)*md+cy(i,9)*md+
     X  cy(i,10)*md)/75.0

        cmz1(i)=(cz(i,1)*mn+cz(i,2)*mcar+cz(i,3)*mcar+cz(i,4)*mo+
     X  cz(i,5)*mo+cz(i,6)*md+cz(i,7)*md+cz(i,8)*md+cz(i,9)*md+
     X  cz(i,10)*md)/75.0

        do 13 j=11,no
        cox(i,j)=cx(i,j)
        coy(i,j)=cy(i,j)
        coz(i,j)=cz(i,j)

        dh1x=cx(i,no+2*(j-11)+1)-cox(i,j)
        dh1y=cy(i,no+2*(j-11)+1)-coy(i,j)
        dh1z=cz(i,no+2*(j-11)+1)-coz(i,j)

        dh2x=cx(i,no+2*(j-11)+2)-cox(i,j)
        dh2y=cy(i,no+2*(j-11)+2)-coy(i,j)
        dh2z=cz(i,no+2*(j-11)+2)-coz(i,j)

        dh1x=dh1x-boxl*anint(dh1x/boxl)
        dh1y=dh1y-boxl*anint(dh1y/boxl)
        dh1z=dh1z-boxl*anint(dh1z/boxl)

        dh2x=dh2x-boxl*anint(dh2x/boxl)
        dh2y=dh2y-boxl*anint(dh2y/boxl)
        dh2z=dh2z-boxl*anint(dh2z/boxl)

        chx(i,j,1)=cox(i,j)+dh1x
        chy(i,j,1)=coy(i,j)+dh1y
        chz(i,j,1)=coz(i,j)+dh1z

        chx(i,j,2)=cox(i,j)+dh2x
        chy(i,j,2)=coy(i,j)+dh2y
        chz(i,j,2)=coz(i,j)+dh2z

        cmx(i,j)=(cox(i,j)*mo+chx(i,j,1)*md+chx(i,j,2)*md)*masinv
        cmy(i,j)=(coy(i,j)*mo+chy(i,j,1)*md+chy(i,j,2)*md)*masinv
        cmz(i,j)=(coz(i,j)*mo+chz(i,j,1)*md+chz(i,j,2)*md)*masinv
13      continue
12      continue

c       Calculate site vectors
	do 14 i=1,ntotal
        do 15 j=1,no
        if (j.le.10) then
	sox(i,j)=cx(i,j)
	soy(i,j)=cy(i,j)
	soz(i,j)=cz(i,j)
        else
	sox(i,j)=cox(i,j)
	soy(i,j)=coy(i,j)
	soz(i,j)=coz(i,j)

	shx(i,j,1)=chx(i,j,1)-cmx(i,j)
	shy(i,j,1)=chy(i,j,1)-cmy(i,j)
	shz(i,j,1)=chz(i,j,1)-cmz(i,j)

	shx(i,j,2)=chx(i,j,2)-cmx(i,j)
	shy(i,j,2)=chy(i,j,2)-cmy(i,j)
	shz(i,j,2)=chz(i,j,2)-cmz(i,j)
        endif
15      continue
14      continue

        do 101 i=1,ntotal
        do 201 j=11,no

c       Calculate minimum periodic distance from water Ow to solute group [k_start..k_end]
        r_min = 1.0e10
        do k=k_start,k_end
        riox=sox(i,j)-sox(i,k)
        rioy=soy(i,j)-soy(i,k)
        rioz=soz(i,j)-soz(i,k)

        riox=riox-boxl*anint(riox/boxl)
        rioy=rioy-boxl*anint(rioy/boxl)
        rioz=rioz-boxl*anint(rioz/boxl)

        r_pair=sqrt(riox**2+rioy**2+rioz**2)
        if (r_pair.lt.r_min) r_min = r_pair
        enddo
        rio(i,j)=r_min

c       Calculate the molecular dipole bisector unit vector
        rhx=(shx(i,j,1)+shx(i,j,2))/2.
        rhy=(shy(i,j,1)+shy(i,j,2))/2.
        rhz=(shz(i,j,1)+shz(i,j,2))/2.

        dipx=(sox(i,j)-cmx(i,j))-rhx
        dipy=(soy(i,j)-cmy(i,j))-rhy
        dipz=(soz(i,j)-cmz(i,j))-rhz
        dip=sqrt(dipx**2+dipy**2+dipz**2)
        edmx(i,j)=dipx/dip
        edmy(i,j)=dipy/dip
        edmz(i,j)=dipz/dip
201     continue
101     continue

        do 300 i=1,ntotal-ntdif
        do 400 k=1,ntdif
        dms1=0.
        dms2=0.
        dmw1=0.
        dmw2=0.

        do 500 j=11,no
        if(rio(i,j).le.rcut_shell) then
        if(rio(i+k-1,j).le.rcut_shell) then
        cosdm=edmx(i,j)*edmx(i+k-1,j)+edmy(i,j)*edmy(i+k-1,j)
     x        +edmz(i,j)*edmz(i+k-1,j)
        dms1=dms1+cosdm
        dms2=dms2+0.5*(3.*cosdm**2-1.)
        ans(k)=ans(k)+1.
        endif
        endif

        if(rio(i,j).gt.rcut_shell) then
        if(rio(i+k-1,j).gt.rcut_shell) then
        cosdmw=edmx(i,j)*edmx(i+k-1,j)+edmy(i,j)*edmy(i+k-1,j)
     x        +edmz(i,j)*edmz(i+k-1,j)
        dmw1=dmw1+cosdmw
        dmw2=dmw2+0.5*(3.*cosdmw**2-1.)
        anw(k)=anw(k)+1.
        endif
        endif
500     continue

        avaus1(k)=avaus1(k)+dms1
        avaus2(k)=avaus2(k)+dms2
        avauw1(k)=avauw1(k)+dmw1
        avauw2(k)=avauw2(k)+dmw2
400     continue
300     continue

        do k=1,ntdif
        avaus1(k)=avaus1(k)/ans(k)
        avaus2(k)=avaus2(k)/ans(k)
        avauw1(k)=avauw1(k)/anw(k)
        avauw2(k)=avauw2(k)/anw(k)
        enddo

        avaus10= avaus1(1)
        avaus20= avaus2(1)
        avauw10= avauw1(1)
        avauw20= avauw2(1)

        do k=1,ntdif
        avaus1(k)=avaus1(k)/avaus10
        avaus2(k)=avaus2(k)/avaus20
        avauw1(k)=avauw1(k)/avauw10
        avauw2(k)=avauw2(k)/avauw20
        enddo

        do k=1,ntdif
        time=float(k)*50*0.0241888*5./1000.
        write(53,222)time,avaus1(k),avauw1(k)
        write(54,222)time,avaus2(k),avauw2(k)
222     format(2x,5f14.9)
        enddo

        stop
        end

