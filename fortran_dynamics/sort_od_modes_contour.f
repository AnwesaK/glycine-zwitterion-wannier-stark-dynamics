c ==============================================================================
c Hydrogen-Bond Acceptor Sorting for Joint (omega, R_{O...D}) Distributions
c System: Aqueous Zwitterionic Glycine-d5 (+D3N-CD2-COO-) in 63 D2O (199 atoms)
c Inputs:
c   - TRAJECTORY_TOT_50  : Atom-ordered CPMD trajectory (12,224 frames = 74 ps)
c   - trajfreq_gly298.freq : CWT instantaneous frequencies (126 O-D modes x 6,112 steps)
c Outputs:
c   - omega_roo_roh_ac_solv_bulk.dat    : All 126 O-D modes with nearest acceptor info
c   - omega_roo_roh_ac_solv_strict.dat  : Carboxylate-bound (-COO-, atoms 4-5) O-D modes
c   - omega_roo_roh_ac_bulk_strict.dat  : Bulk D2O O-D modes (partner > 10, R >= 3.35 A)
c ==============================================================================

	integer i,j,k,l,p
        dimension it(62000,200)
	dimension cx(62000,200),cy(62000,200),cz(62000,200)
	dimension vx(62000,200),vy(62000,200),vz(62000,200)
	dimension cmx(62000,100),cmy(62000,100),cmz(62000,100)
	dimension snx(62000,100),sny(62000,100),snz(62000,100)
	dimension shx(62000,76,2),shy(62000,76,2),shz(62000,76,2)
        dimension edmx(62000,76,2),edmy(62000,76,2),edmz(62000,76,2)
        dimension bcmx(62000),bcmy(62000),bcmz(62000)
        dimension cox(62000,76),coy(62000,76),coz(62000,76)
        dimension chx(62000,76,2),chy(62000,76,2),chz(62000,76,2)
c
	dimension histt(800),histth(800),sumh(800),ph(10),phnew(10)
	dimension histt1(800),histth1(800),sumh1(800)
	dimension rnh(200),rhn(200),rn(200),rhnp(200)
	dimension avaun1s(62000),avaun2s(62000),anns(62000),tag(62000)
	dimension avauc1s(62000),avauc2s(62000),ancs(62000)
	dimension avaup1s(62000),avaup2s(62000),anps(62000)
c
	dimension avaun1b(62000),avaun2b(62000),annb(62000)
	dimension avauc1b(62000),avauc2b(62000),ancb(62000)
	dimension avaup1b(62000),avaup2b(62000),anpb(62000)
c
	dimension amode(200),time(62000),freq(200,62000)
	dimension roo(200,62000),rho(200,62000),theta(200,62000)
	dimension rcl(200,62000)
	dimension count(200),part(200,62000)
	real mas,masinv,mn,md
c
	open (unit=51,file='TRAJECTORY_TOT_50')
	open (unit=52,file='trajfreq_gly298.freq')
	open (unit=53,file='omega_roo_roh_ac_solv_bulk.dat')
	open (unit=54,file='omega_roo_roh_ac_solv_strict.dat')
	open (unit=55,file='omega_roo_roh_ac_bulk_strict.dat')
c
        zmas=16.+2.+2.
        zmasinv=1./(16.+2.+2.)
        zmn=16.
        zmd=2.
        zmhal=75.
        zmo=zmn
        mcar=12.
        mhal=14.

	do i=1,126
	do j=1,6112
	read(52,*)amode(i),time(j),freq(i,j)
	enddo
	enddo
c
        do i=1,10000
        avaun1s(i)=0.
        avaun2s(i)=0.
	anns(i)=0.
c
        avauc1s(i)=0.
        avauc2s(i)=0.
	ancs(i)=0.
c
        avaup1s(i)=0.
        avaup2s(i)=0.
	anps(i)=0.
        enddo
c
        do i=1,10001
        avaun1b(i)=0.
        avaun2b(i)=0.
	annb(i)=0.
c
        avauc1b(i)=0.
        avauc2b(i)=0.
	ancb(i)=0.
c
        avaup1b(i)=0.
        avaup2b(i)=0.
	anpb(i)=0.
        enddo
c
	do i=1,800
	histt(i)=0.
	histth(i)=0.
	sumh(i)=0.
	enddo
c
	do i=1,10
	ph(i)=0.
	enddo
c
	nbin=500
	delr=0.02
	boxl=12.418
	au2a=0.529177
c
	ntotal=61120/5
	ntdif=ntotal/2-10
	natom=199
c
        nn=73
        nh=126
        no=nn
        no1=no-10
        zmassbox=1.*zmhal+float(no1)*zmo+float(nh)*zmd
c
	do i=1,ntotal
	do j=1,natom
	read(51,*)it(i,j),cx(i,j),cy(i,j),cz(i,j),vx(i,j),vy(i,j),vz(i,j)
	enddo
	enddo
c
c	Change to Angstrom units
	do 10 i=1,ntotal
	do 11 j=1,natom
	cx(i,j)=cx(i,j)*au2a
	cy(i,j)=cy(i,j)*au2a
	cz(i,j)=cz(i,j)*au2a
11	continue
10	continue

c       Remove COM motion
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
        bcmx(i)=bcmx(i)+cx(i,j)*zmo
        bcmy(i)=bcmy(i)+cy(i,j)*zmo
        bcmz(i)=bcmz(i)+cz(i,j)*zmo
        endif
        endif
        if (j.gt.5) then
        if (j.le.10) then
        bcmx(i)=bcmx(i)+cx(i,j)*zmd
        bcmy(i)=bcmy(i)+cy(i,j)*zmd
        bcmz(i)=bcmz(i)+cz(i,j)*zmd
        endif
        endif
        if (j.ge.11) then
        if (j.le.73) then
        bcmx(i)=bcmx(i)+cx(i,j)*zmo
        bcmy(i)=bcmy(i)+cy(i,j)*zmo
        bcmz(i)=bcmz(i)+cz(i,j)*zmo
        endif
        endif
        if (j.gt.73) then
        bcmx(i)=bcmx(i)+cx(i,j)*zmd
        bcmy(i)=bcmy(i)+cy(i,j)*zmd
        bcmz(i)=bcmz(i)+cz(i,j)*zmd
        endif
        enddo
        enddo
c
        do i=1,ntotal
        do j=1,natom
        cx(i,j)=cx(i,j)-bcmx(i)/zmassbox
        cy(i,j)=cy(i,j)-bcmy(i)/zmassbox
        cz(i,j)=cz(i,j)-bcmz(i)/zmassbox
        enddo
        enddo
c
c       Assigning coordinates & minimum-image intramolecular O-D vectors
        do i=1,ntotal
        do p=1,10
        cox(i,p)=cx(i,p)
        coy(i,p)=cy(i,p)
        coz(i,p)=cz(i,p)
c
        do1x=cox(i,p)
        do1y=coy(i,p)
        do1z=coz(i,p)
        do1x=do1x-boxl*anint(do1x/boxl)
        do1y=do1y-boxl*anint(do1y/boxl)
        do1z=do1z-boxl*anint(do1z/boxl)
c
        cox(i,p)=do1x
        coy(i,p)=do1y
        coz(i,p)=do1z
        enddo
        enddo

        do i=1,ntotal
        do j=11,73
        cox(i,j)=cx(i,j)
        coy(i,j)=cy(i,j)
        coz(i,j)=cz(i,j)
c
        do1x=cox(i,j)
        do1y=coy(i,j)
        do1z=coz(i,j)
        do1x=do1x-boxl*anint(do1x/boxl)
        do1y=do1y-boxl*anint(do1y/boxl)
        do1z=do1z-boxl*anint(do1z/boxl)
c
        cox(i,j)=do1x
        coy(i,j)=do1y
        coz(i,j)=do1z
c
        chx(i,j,1)=cx(i,no1+2*j-11)
        chy(i,j,1)=cy(i,no1+2*j-11)
        chz(i,j,1)=cz(i,no1+2*j-11)
c
        chx(i,j,2)=cx(i,no1+2*j-10)
        chy(i,j,2)=cy(i,no1+2*j-10)
        chz(i,j,2)=cz(i,no1+2*j-10)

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
c       Calculation of center of mass
        do 12 i=1,ntotal
        do 13 j=1,73
        if (j.le.10) then
        cmx(i,j)=(cx(i,1)*mhal+cx(i,2)*mcar+cx(i,3)*mcar+cx(i,4)*zmo+
     X  cx(i,5)*zmo+cx(i,6)*zmd+cx(i,7)*zmd+cx(i,8)*zmd+cx(i,9)*zmd+
     X  cx(i,10)*zmd)/75.0

        cmy(i,j)=(cy(i,1)*mhal+cy(i,2)*mcar+cy(i,3)*mcar+cy(i,4)*zmo+
     X  cy(i,5)*zmo+cy(i,6)*zmd+cy(i,7)*zmd+cy(i,8)*zmd+cy(i,9)*zmd+
     X  cy(i,10)*zmd)/75.0

        cmz(i,j)=(cz(i,1)*mhal+cz(i,2)*mcar+cz(i,3)*mcar+cz(i,4)*zmo+
     X  cz(i,5)*zmo+cz(i,6)*zmd+cz(i,7)*zmd+cz(i,8)*zmd+cz(i,9)*zmd+
     X  cz(i,10)*zmd)/75.0
        else
        cmx(i,j)=(cox(i,j)*zmo+chx(i,j,1)*zmd+chx(i,j,2)*zmd)
     x           *zmasinv
        cmy(i,j)=(coy(i,j)*zmo+chy(i,j,1)*zmd+chy(i,j,2)*zmd)
     x           *zmasinv
        cmz(i,j)=(coz(i,j)*zmo+chz(i,j,1)*zmd+chz(i,j,2)*zmd)
     x           *zmasinv
        endif
13      continue
12      continue

c       Calculate site vectors
        do 14 i=1,ntotal
        do 15 j=1,73
        if (j.le.10) then
        snx(i,j)=cox(i,j)-cmx(i,j)
        sny(i,j)=coy(i,j)-cmy(i,j)
        snz(i,j)=coz(i,j)-cmz(i,j)
        else
        snx(i,j)=cox(i,j)-cmx(i,j)
        shx(i,j,1)=chx(i,j,1)-cmx(i,j)
        shx(i,j,2)=chx(i,j,2)-cmx(i,j)
c
        sny(i,j)=coy(i,j)-cmy(i,j)
        shy(i,j,1)=chy(i,j,1)-cmy(i,j)
        shy(i,j,2)=chy(i,j,2)-cmy(i,j)
c
        snz(i,j)=coz(i,j)-cmz(i,j)
        shz(i,j,1)=chz(i,j,1)-cmz(i,j)
        shz(i,j,2)=chz(i,j,2)-cmz(i,j)
        endif
15      continue
14      continue

	do 100 i=1,ntotal
	do 200 j=11,73

c	Calculate intramolecular O-D distance
	do m=1,2
	rnhx=-snx(i,j)+shx(i,j,m)
	rnhy=-sny(i,j)+shy(i,j,m)
	rnhz=-snz(i,j)+shz(i,j,m)
	rnh(m)=sqrt(rnhx**2+rnhy**2+rnhz**2)
	enddo

c       --- Mode m = 1: Find shortest intermolecular D...Acceptor distance ---
	do 300 k=1,73
	rmx=cmx(i,k)-cmx(i,j)
	rmy=cmy(i,k)-cmy(i,j)
	rmz=cmz(i,k)-cmz(i,j)
c
	rmx=rmx-boxl*anint(rmx/boxl)
	rmy=rmy-boxl*anint(rmy/boxl)
	rmz=rmz-boxl*anint(rmz/boxl)
c
	m=1
	rhnx=rmx+snx(i,k)-shx(i,j,m)
	rhny=rmy+sny(i,k)-shy(i,j,m)
	rhnz=rmz+snz(i,k)-shz(i,j,m)
	rhn(k)=sqrt(rhnx**2+rhny**2+rhnz**2)

	rnx=rmx+snx(i,k)-snx(i,j)
	rny=rmy+sny(i,k)-sny(i,j)
	rnz=rmz+snz(i,k)-snz(i,j)
	rn(k)=sqrt(rnx**2+rny**2+rnz**2)
c
	if (k.eq.j) then
	rhn(k)=100.
	rn(k)=100.
	endif
300	continue
c
	do k=1,73
	rhnp(k)=rhn(k)
	tag(k)=float(k)
	enddo
c
	do l=1,73
	do k=1,72
	if (rhnp(k).le.rhnp(k+1)) then
         go to 20
	else
	thn=rhnp(k)
	tagc=tag(k)
	rhnp(k)=rhnp(k+1)
	tag(k)=tag(k+1)
	rhnp(k+1)=thn
	tag(k+1)=tagc
	endif
20	continue
	enddo
	enddo
c
	mode=2*(j-11)+m
	kk=tag(1)
	rho(mode,i)=rhn(kk)
	roo(mode,i)=rn(kk)
	part(mode,i)=float(kk)

	ctheta=(roo(mode,i)**2+rnh(m)**2-rho(mode,i)**2)/
     x         (2.*roo(mode,i)*rnh(m))
	theta(mode,i)=(180./3.14159)*acos(ctheta)

c       --- Mode m = 2: Find shortest intermolecular D...Acceptor distance ---
	do 310 k=1,73
	rmx=cmx(i,k)-cmx(i,j)
	rmy=cmy(i,k)-cmy(i,j)
	rmz=cmz(i,k)-cmz(i,j)
c
	rmx=rmx-boxl*anint(rmx/boxl)
	rmy=rmy-boxl*anint(rmy/boxl)
	rmz=rmz-boxl*anint(rmz/boxl)
c
	m=2
	rhnx=rmx+snx(i,k)-shx(i,j,m)
	rhny=rmy+sny(i,k)-shy(i,j,m)
	rhnz=rmz+snz(i,k)-shz(i,j,m)
	rhn(k)=sqrt(rhnx**2+rhny**2+rhnz**2)

	rnx=rmx+snx(i,k)-snx(i,j)
	rny=rmy+sny(i,k)-sny(i,j)
	rnz=rmz+snz(i,k)-snz(i,j)
	rn(k)=sqrt(rnx**2+rny**2+rnz**2)
c
	if (k.eq.j) then
	rhn(k)=100.
	rn(k)=100.
	endif
310	continue
c
	do k=1,73
	rhnp(k)=rhn(k)
	tag(k)=float(k)
	enddo
c
	do l=1,73
	do k=1,72
	if (rhnp(k).le.rhnp(k+1)) then
         go to 210
	else
	thn=rhnp(k)
	tagc=tag(k)
	rhnp(k)=rhnp(k+1)
	tag(k)=tag(k+1)
	rhnp(k+1)=thn
	tag(k+1)=tagc
	endif
210	continue
	enddo
	enddo
c
	mode=2*(j-11)+m
	kk=tag(1)
	rho(mode,i)=rhn(kk)
	roo(mode,i)=rn(kk)
	part(mode,i)=float(kk)
	
	ctheta=(roo(mode,i)**2+rnh(m)**2-rho(mode,i)**2)/
     x         (2.*roo(mode,i)*rnh(m))
	theta(mode,i)=(180./3.14159)*acos(ctheta)

c       Calculate solute-water reference distance rcl
	rmx=cmx(i,1)-cmx(i,j)
	rmy=cmy(i,1)-cmy(i,j)
	rmz=cmz(i,1)-cmz(i,j)
c
	rmx=rmx-boxl*anint(rmx/boxl)
	rmy=rmy-boxl*anint(rmy/boxl)
	rmz=rmz-boxl*anint(rmz/boxl)
c
	rnx=rmx+snx(i,1)-snx(i,j)
	rny=rmy+sny(i,1)-sny(i,j)
	rnz=rmz+snz(i,1)-snz(i,j)
	m1=2*(j-11)+1
	m2=2*(j-11)+2
	rcl(m1,i)=sqrt(rnx**2+rny**2+rnz**2)
	rcl(m2,i)=sqrt(rnx**2+rny**2+rnz**2)
200	continue
100	continue

c       Write full dataset (unit=53), -COO- shell (unit=54), and bulk D2O (unit=55)
	do i=1,126
	do j=1,6112
	write(53,9990)i,time(j),freq(i,j),rho(i,2*j),roo(i,2*j),
     x             theta(i,2*j),part(i,2*j),rcl(i,2*j)
	enddo
	enddo
	
	do i=1,126
	do j=1,6112
	if (part(i,2*j).ge.4.and.part(i,2*j).le.5) then
	write(54,9990)i,time(j),freq(i,j),rho(i,2*j),roo(i,2*j),
     x             theta(i,2*j),part(i,2*j),rcl(i,2*j)
        endif
        enddo
        enddo

9990    format(i9,2x,7f12.5)

	do i=1,126
	do j=1,6112
	if (part(i,2*j).gt.10) then
	if (rcl(i,2*j).ge.3.35) then
	write(55,9990)i,time(j),freq(i,j),rho(i,2*j),roo(i,2*j),
     x             theta(i,2*j),part(i,2*j),rcl(i,2*j)
	endif
	endif
	enddo
	enddo

        stop
        end

