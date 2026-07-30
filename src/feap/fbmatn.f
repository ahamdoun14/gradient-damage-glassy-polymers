C**C*DECK FBMATN
C     VERZEICHNIS:        FEAP/FEABA
c>   \file
c>    Switch to geometric nonlinear material model.
c***********************************************************************
c>    Switch to geometric nonlinear material model.
c>
c>   \author R. Mahnken
c>
c>   \param[in]  imate
c>                      1. fbneo():   Neo Hooke Material
c>                      2. fbstve():  Saint-Venant Kirchhoff
c>                      3. fbmisg():  von Mises plasticity
c>                         - itype = 1: linear hardening
c>                         - itype = 2: exponent. hardening
c>                      4. ?
c>                      5. fblog():   fdp plasticity
c>                         - itype = 1: linear hardening
c>                         - itype = 2: exponent. hardening
c>                      6. ?
c>                      7. fbogde():  Ogden material
c>                      8. fbneok():  Neo Hooke Material, nearly
c>                                    incompressible
c>                      9. fbneov():  Neo Hooke Material, viscoelastic
c>                      10. fbneokp(): Neo Hooke Material, plastic
c>                                    (isotropic and kin)
c>                      11. fbneokd(): Neo Hooke Material,
c>                                    plastic & damage
c>                      12. fbneoki(): Neo Hooke Material, plastic
c>                      13. fbgurl():  Gurson, Sandra
c>                      14. fbfini():  Finite deformation (Haupt,
c>                                    Hackenberg,...)
c>                      15. fbneoc():  Neo Hooke for cubic symmetry
c>                      16. fbglfi():  adhesive materials
c>                      17. fbspac():  anisotropic materials based on
c>                                    space invariant
c>                      18. kset():    Set-Hill strain tensor
c>                                    (04.03.2008)
c>                      19. ?
c>                      20. fbpreg():  preprag with curing (20.01.2010)
c>                      21. fbrisa():  Rivlin-Saunders (polynomial)
c>                                    hyperel. (Widany, Ok.11)
c>                      22. fbaimi():  large strain anisotropy
c>                                    (Caylak 20.11.11)
c>                      23. fbfinvis(): Finite viscoelasticity
c>                                     (Widany, 2012)
c>                      24. fbhyper():  UHYPER wrapper (Widany, 2012)
c>                      25. fbneomic(): Neo Hooke, Micro Continuum
c>                                      (Leismann, 2013)
c***********************************************************************
      SUBROUTINE FBMATN (jsw,isw,imate,incr,isym,nhis,nhis3,iptyp,
     &                   nstr,nq,npvpf5,tpvpf,
     &                   ieul,para,npar,ff,ffn,temp,tempn,
     &                   his,his2,plotv,nplotv,
     &                   sig,cm,detff,ifail,dtime,timef,
     &                   energy,energydx,coordgp,
     &                   npar_act,kpar,his3,dksig,dkff,dkffn,
     &                   imix,sigvol,xc,dksigvol,gmet,
     &                   shp,ndm,nnode,verbsgp,lpv, 
cc   &                   fmic2,ct21  ,ct32 ,cmmic,x1,  ! Micro-morph mit SET
     &                   ffmic,sigmic,cmmic,ffin,x1,  ! Leismann
     &                   nmicf,ix2,ix3,ix4,ix5)       ! Micro-morph mit SET
      
c***********************************************************************
      implicit double precision (a-h,o-z)
      dimension  ff(*), ffn(*), sig(*), cm(*), his(*),his2(*),
     &           plotv(*),para(*),gmet(*),shp(*)
      dimension  kpar(*),his3(*),dksig(*),dkff(*),dkffn(*),dksigvol(*)
      dimension  timea(2),hh(50),deleps_umat(6),epsn_umat(6),
     &           his_umat(50)
      dimension energydx(*),coordgp(*),sigmat(3,3),
     &          energy(*),timef(*),verbsgp(*)
c..Micromorphic continuum
      dimension  ffmic(*),sigmic(*),cmmic(*),ffin(*)   !Leismann
c..Dummy
      dimension x1(1)
c..VUMAT
      dimension defgradOld(1,9), defgradNew(1,9), 
     &          tempOld(1), tempNew(1),
     &          enerInternOld(1), enerInelasOld(1),
     &          enerInternNew(1), enerInelasNew(1),epsnh(6),
     &          stretchOld(1,6), stretchNew(1,6)

      character*10 tpvpf(30)
      character*8 cmname
      character*80 vum_cmname
      INCLUDE 'iofile.inc'
      INCLUDE 'prlod.inc'

c...Energy initialisieren
      if (jsw .eq. 4) CALL PZEROD(energy,10) 

      imateh =imate

      if (imateh .gt. 2000) then
          if (jsw .eq. 1 .or. jsw .eq. 2 .or. jsw .eq. 3)
     &       imateh = imateh - 2000
      endif

      if (imateh .gt. 2000)  goto 1500    ! GOTO Vumat

      if (imateh .gt. 1000) then
          if (jsw .eq. 1 .or. jsw .eq. 2 .or. jsw .eq. 3)
     &       imateh = imateh - 1000
      endif

      if (imateh .gt. 1000)  goto 500


c------------------------------------
c....Neo-Hooke
c------------------------------------
      if (imateh .eq. 1)    then
           CALL FBNEO (jsw,imate,incr,isym,nhis,nhis3,iptyp,
     &                  nstr,npvpf5,tpvpf,
     &                  ieul,para,npar,ff,
     &                  plotv,nplotv,
     &                  sig,cm,detff,ifail)
c------------------------------------
c....St Venant Kirchhoff
c------------------------------------
      else if (imateh .eq. 2)    then
           CALL FBSTVE (jsw,imate,incr,isym,nhis,nhis3,iptyp,
     &                  nstr,npvpf5,tpvpf,
     &                  ieul,para,ff,
     &                  plotv,nplotv,
     &                  sig,cm,detff,ifail)
c-----------------------------------------------
c....von Mises plasticity with Green strains
c-----------------------------------------------
      else if (imateh .eq. 3)   then
           CALL FBMISG (jsw,imate,incr,isym,nhis,nhis3,iptyp,
     &                  nstr,nq,npvpf5,tpvpf,
     &                  ieul,para,ff,ffn,
     &                  his,his2,plotv,nplotv,
     &                  sig,cm,detff,ifail,
     &                  npar_act,kpar,his3,dksig,dkff,dkffn)
c------------------------------------------------
c....finite def. plasticity with log. strains
c------------------------------------------------
      else if (imateh .eq. 5)   then
           CALL FBLOG (jsw,imate,incr,isym,nhis,nhis3,iptyp,
     &                 nstr,nq,npvpf5,tpvpf,
     &                 ieul,para,npar,ff,ffn,
     &                 his,his2,plotv,nplotv,
     &                 sig,cm,detff,ifail,dtime,temp,tempn,
     &                 npar_act,kpar,his3,dksig,dkff,dkffn,
     &                 energy, imix,sigvol,xc,dksigvol)

c..  Platz fuer stressOld reservieren
      if (jsw .le. 2 .and. imate .gt. 2000) then
         if (iptyp .lt. 4) then
             nhis = nhis + 9 + 2  ! in vumat wird ff gespeichert
         else
             nhis = nhis + 9 + 2
cc       else
cc           stop '**** fbmatl: iptyp is wrong '
         endif
c...Sonderfall GLUV wegen Zufallsgenerator
         itype = para(1) 
         if (itype .gt. 130 .and. itype .lt. 140)  then 
            nhis = nhis + 1
         endif
      endif


c------------------------------------
c...Ogden type material
c------------------------------------
      else if (imateh .eq. 7)   then
           CALL FBOGDE (jsw,imate,incr,isym,nhis,nhis3,iptyp,
     &                  nstr,npvpf5,tpvpf,
     &                  ieul,para,npar,ff,
     &                  plotv,nplotv,
     &                  sig,cm,detff,ifail,
     &                  npar_act,kpar,dksig,dkff,
     &                  imix,sigvol,xc,dksigvol)
c--------------------------------------------------
c....Neo-Hooke, nearly incompressible (13.01.98)
c--------------------------------------------------
      else if (imateh .eq. 8)    then
           CALL FBNEOK (jsw,imate,incr,isym,nhis,nhis3,iptyp,
     &                  nstr,npvpf5,tpvpf,
     &                  ieul,para,ff,
     &                  plotv,nplotv,
     &                  sig,cm,detff,ifail,imix,sigvol,xc)
c--------------------------------------------------
c....Neo-Hooke, viscoelastic (23.02.98)
c--------------------------------------------------
      else if (imateh .eq. 9)    then
cc         stop '**** stop: fbmatn: check new version with dt in vwres'
           CALL FBNEOV (jsw,imate,incr,isym,nhis,nhis3,iptyp,
     &                  nstr,npvpf5,tpvpf,
     &                  ieul,para,ff,dtime,
     &                  his,his2,plotv,nplotv,
     &                  sig,cm,detff,ifail,npar)
c------------------------------------------------------
c....finite deformations plasticity
c------------------------------------------------------
      else if (imateh .eq. 10)   then
cc         CALL FBNEOKP (jsw,imate,incr,nhis,iptyp,
cc   &                   nstr,npvpf5,tpvpf,plotv,nplotv,
cc   &                   nq,detff,
cc   &                   ieul,para,npar,ff,ffn,his,his2,sig,
cc   &                   cm,ifail)
           stop'**** fbmatn: fbneokp  not implemented'
c------------------------------------------------------
c....finite deformations plasticity & damage
c------------------------------------------------------
      else if (imateh .eq. 11)   then
cc         CALL FBNEOKD (jsw,imate,incr,nhis,iptyp,
cc   &                   nstr,npvpf5,tpvpf,plotv,nplotv,
cc   &                   nq,detff,
cc   &                   ieul,para,npar,ff,ffn,his,his2,sig,
cc   &                   cm,ifail)
           stop'**** fbmatn: fbneokd  not implemented'
c------------------------------------------------------
c....finite deformations plasticity
c------------------------------------------------------
      else if (imateh .eq. 12)   then
cc         CALL FBNEOKI (jsw,imate,incr,nhis,iptyp,
cc   &                   nstr,npvpf5,tpvpf,plotv,nplotv,
cc   &                   nq,detff,
cc   &                   ieul,para,npar,ff,ffn,his,his2,sig,
cc   &                   cm,ifail,gmet)
           stop'**** fbmatn: fbneoki  not implemented'
c------------------------------------------------------
c....Gurson, Sandra
c------------------------------------------------------
      else if (imateh .eq. 13)   then
cc         CALL FBGURL  (jsw,imate,nhis,iptyp,nstr,npvpf5,
cc   &                   tpvpf,para,npar,detff,his,his2,ieul,
cc   &                   ff, ffn, plotv,nplotv,sig,cm,ifail,
cc   &                   gmet,kpar,npar_act)
           stop'**** fbmatn: fbgurl  not implemented'
c------------------------------------------------------
c....Finite deformation  (Haupt, Hackenberg,...)
c------------------------------------------------------
      else if (imateh .eq. 14)   then
           CALL FBFINI (jsw,imate,incr,isym,nhis,nhis3,iptyp,
     &                 nstr,nq,npvpf5,tpvpf,
     &                 ieul,para,npar,ff,ffn,
     &                 his,his2,plotv,nplotv,
     &                 sig,cm,detff,ifail,dtime,
     &                 npar_act,kpar,his3,dksig,dkff,dkffn,gmet)
cc           stop'**** fbmatn: fbfini  not implemented'

c--------------------------------------------------
c....Neo-Hooke, for cubic symmetry (05.03.01)
c--------------------------------------------------
      else if (imateh .eq. 15)    then
           CALL FBNEOC (jsw,imate,incr,isym,nhis,nhis3,iptyp,
     &                  nstr,npvpf5,tpvpf,
     &                  ieul,para,ff,
     &                  plotv,nplotv,
     &                  sig,cm,detff,ifail)
cc           stop'**** fbmatn: fbneoc  not implemented'
c--------------------------------------------------
c....adhesive  (20.04.04)
c--------------------------------------------------
      else if (imateh .eq. 16)    then
           CALL FBGLFI (jsw,imate,incr,isym,nhis,nhis3,iptyp,
     &                 nstr,nq,npvpf5,tpvpf,
     &                 ieul,para,npar,ff,ffn,
     &                 his,his2,plotv,nplotv,
     &                 sig,cm,detff,ifail,dtime,
     &                 npar_act,kpar,his3,dksig,dkff,dkffn,gmet)
cc           stop'**** fbmatn: kglfi  not implemented'
c--------------------------------------------------
c....space invariant  (05.05.04)
c--------------------------------------------------
      else if (imateh .eq. 17)    then
           CALL KSPAC (jsw,imate,incr,isym,nhis,nhis3,iptyp,
     &                 nstr,nq,npvpf5,tpvpf,
     &                 ieul,para,npar,ff,ffn,
     &                 his,his2,plotv,nplotv,
     &                 sig,cm,detff,ifail,dtime,temp,tempn,
     &                 npar_act,kpar,his3,dksig,dkff,dkffn,gmet)
cc           stop'**** kspac: fbfini  not implemented'
c--------------------------------------------------
c....Set-Hill   (05.03.08)
c--------------------------------------------------
      else if (imateh .eq. 18)    then
           CALL FBSET (jsw,imate,incr,isym,nhis,nhis3,iptyp,
     &                 nstr,nq,npvpf5,tpvpf,
     &                 ieul,para,npar,ff,ffn,
     &                 his,his2,plotv,nplotv,
     &                 sig,cm,detff,ifail,dtime,timef,temp,tempn,
     &                 npar_act,kpar,his3,dksig,dkff,dkffn,
     &                 energy,imix,sigvol,xc,dksigvol, 
     &                 verbsgp,ndm,lpv,
c    &                 ffmic, sigmic,  nmicf)     ! Micro-morph mit SET
     &                 ffmic,sigmic,cmmic,nmicf)   ! Leismann
cc   &                 fmic2,ct21,ct32 ,cmmic,ffin,  ! Micro-morph mit SET
c
c
c           stop'**** fbmatn: kset  not implemented'
c--------------------------------------------------
c....Set-Hill   (05.03.08)
c--------------------------------------------------
      else if (imateh .eq. 19)    then
           CALL KSEHI (jsw,imate,incr,isym,nhis,nhis3,iptyp,
     &                 nstr,nq,npvpf5,tpvpf,
     &                 ieul,para,npar,ff,ffn,
     &                 his,his2,plotv,nplotv,
     &                 sig,cm,detff,ifail,dtime,temp,tempn,
     &                 npar_act,kpar,his3,dksig,dkff,dkffn,gmet)
cc           stop'**** ksehi: fbfini  not implemented'
c--------------------------------------------------
c....fbpreg (Jan. 2010)
c--------------------------------------------------
      else if (imateh .eq. 20)    then
           CALL FBPREG (jsw,imate,incr,isym,nhis,nhis3,iptyp,
     &                  nstr,npvpf5,tpvpf,
     &                  ieul,para,npar,ff,ffn, 
     &                  plotv,nplotv,
     &                  sig,cm,detff,ifail,dtime,temp,tempn,
     &                  his,his2)
c------------------------------------
c....Rivlin-Saunders (polynomial) Hyperelasticity
c------------------------------------
      else if (imateh .eq. 21)    then
           CALL FBRISA (jsw,imate,incr,isym,nhis,nhis3,iptyp,
     &                  nstr,npvpf5,tpvpf,
     &                  ieul,para,ff,
     &                  plotv,nplotv,
     &                  sig,cm,detff,ifail,imix,sigvol,xc,
     &                  npar_act,kpar,dksig,dkff,dksigvol,npar)
c------------------------------------
c....large strain anisotropy (Caylak 30.11.11)
c------------------------------------
      else if (imateh .eq. 22)    then
           CALL FBAIMI (jsw,imate,incr,isym,nhis,nhis3,iptyp,
     &                 nstr,nq,npvpf5,tpvpf,
     &                 ieul,para,npar,ff,ffn,
     &                 his,his2,plotv,nplotv,
     &                 sig,cm,detff,ifail,dtime,temp,dtemp, 
     &                 npar_act,kpar,his3,dksig,dkff,dkffn,gmet)
cc           stop'**** fbmatn: fbaimi  not implemented'
c------------------------------------
c....fbfinvis: Finite viscoelasticity (Widany, 2012)
c------------------------------------
      else if (imateh .eq. 23)    then
c           CALL FBFINVIS (jsw,imate,incr,isym,nhis,
c     &                     nhis3,iptyp,nstr,npvpf5,tpvpf,
c    &                   ieul,para,ff,plotv,nplotv,
c     &                   sig,cm,detff,ifail,dtime,imix,
c     &                   sigvol,xc,npar_act,kpar,dksig,
c     &                   dkff,dksigvol,npar,his,his2,his3)
           stop'**** fbmatn: fbfinvis not implemented'
c----------------------------------------------------------
c.....Abaqus UHYPER wrapper
c---------------------------------------------------------
      else if (imateh .eq. 24)    then
           CALL FBHYPER (jsw,imate,incr,isym,nhis,nhis3,iptyp,
     &                  nstr,npvpf5,tpvpf,
     &                  ieul,para,ff,
     &                  plotv,nplotv,
     &                  sig,cm,detff,ifail,imix,sigvol,xc,
     &                  npar_act,kpar,dksig,dkff,dksigvol,npar,his,his2,
     &                  temp)
c           stop'**** FBMATN: FBHYPER not implemented'
c------------------------------------
c....Neo-Hooke Micro Continuum
c------------------------------------
      else if (imateh .eq. 25)    then
           CALL FBNEOMIC (jsw,imate,incr,isym,nhis,nhis3,iptyp,
     &                   nstr,npvpf5,tpvpf,
     &                   ieul,para,npar,ff,
     &                   plotv,nplotv,
     &                   sig,cm,detff,ifail,
     &                   ffmic,sigmic,cmmic,ffin)
c--------------------------------------------------
c....stop
c--------------------------------------------------
       else
           write(jfile,fmt='('' **** inp02-(1): imateh = '',i4,
     &       '' not implemented'')')imateh
           stop'**** fbmatn: imate  not implemented'
      endif
      return


c--------------------------------------------------------
c....Umat routines
c--------------------------------------------------------
 500  continue

      if (jsw .gt. 3) then
      endif

      if (nstr .eq. 4)  then
         ff(3) = 0.d0
         ff(6) = 0.d0
         ff(7) = 0.d0
         ff(8) = 0.d0
         ffn(3) = 0.d0
         ffn(6) = 0.d0
         ffn(7) = 0.d0
         ffn(8) = 0.d0
      endif

      if (incr .eq. 0) CALL PZEROD (ffn,9)

      jfileh = jfile

      if (nhis .gt. 50)   stop'**** nhis_umat zu klein'
      do i = 1,nhis
         his_umat(i) = his(i)
      enddo
      pnewdt = 1.5d0
      imateh = imate - 1000
      dtemp = temp - tempn

c--------------------------------------------------
c....Neo-Hooke, nearly incompressible (13.01.98)
c--------------------------------------------------
      if (imate .eq. 1001)    then
      npar = 3
c      CALL UMATNEOK (sig,his_umat,cm,sse,spd,scd,
c     &                 rpl,hh,hh,hh,
c     &                 epsn_umat,deleps_umat,timea,dtime,tempn,dtemp,
c     &                 hh,hh,cmname,
c     &                 ndi,nshr,nstr,nhis,para,npar,
c     &                 hh,hh,pnewdt,
c     &    celent,ffn,ff,noel,npt,layer,kspt,kstep,kinc)
       stop'**** umatneok not active'

c--------------------------------------------------
c....log-routines
c--------------------------------------------------
      else if (imate .eq. 1005)    then

c.... Adhesive material (Schlimmer)

      itype = int(para(1))
        if (itype .ge. 91 .and. itype .lt. 100)   then
         npar = 15
c         CALL UMATLOGT (sig,his_umat,cm,sse,spd,scd,
c     &                 rpl,hh,hh,hh,
c     &                 epsn_umat,deleps_umat,timea,dtime,tempn,dtemp,
c     &                 hh,hh,cmname,
c     &                 ndi,nshr,nstr,nhis,para,npar,
c     &                 hh,hh,pnewdt,
c     &    celent,ffn,ff,noel,npt,layer,kspt,kstep,kinc)
         stop'**** umatlogt not active'
        else if (itype .eq. 81)   then
         npar = 14
c         CALL UMATLOGU (sig,his_umat,cm,sse,spd,scd,
c     &                 rpl,hh,hh,hh,
c     &                 epsn_umat,deleps_umat,timea,dtime,tempn,dtemp,
c     &                 hh,hh,cmname,
c     &                 ndi,nshr,nstr,nhis,para,npar,
c     &                 hh,hh,pnewdt,
c     &    celent,ffn,ff,noel,npt,layer,kspt,kstep,kinc)
         stop'**** umatlogu not active'
        else if (itype .eq. 72)   then
         npar = 23
c         CALL UMATLOGA (sig,his_umat,cm,sse,spd,scd,
c     &                 rpl,hh,hh,hh,
c     &                 epsn_umat,deleps_umat,timea,dtime,tempn,dtemp,
c     &                 hh,hh,cmname,
c     &                 ndi,nshr,nstr,nhis,para,npar,
c     &                 hh,hh,pnewdt,
c     &    celent,ffn,ff,noel,npt,layer,kspt,kstep,kinc)
        stop'**** umatloga not active'
c...trip
        else if (itype .ge. 101 .and. itype .lt. 110)   then
         npar = 25
c         CALL UMLOGR (sig,his_umat,cm,sse,spd,scd,
c     &                 rpl,hh,hh,hh,
c     &                 epsn_umat,deleps_umat,timea,dtime,tempn,dtemp,
c     &                 hh,hh,cmname,
c     &                 ndi,nshr,nstr,nhis,para,npar,
c     &                 hh,hh,pnewdt,
c     &    celent,ffn,ff,noel,npt,layer,kspt,kstep,kinc)
        stop'**** umlogr not active'

c...bain
        else if (itype .ge. 121 .and. itype .lt. 130)   then
         npar = 43
c         CALL UMATLOGI (sig,his_umat,cm,sse,spd,scd,
c     &                 rpl,hh,hh,hh,
c     &                 epsn_umat,deleps_umat,timea,dtime,tempn,dtemp,
c     &                 hh,hh,cmname,
c     &                 ndi,nshr,nstr,nhis,para,npar,
c     &                 hh,hh,pnewdt,
c     &    celent,ffn,ff,noel,npt,layer,kspt,kstep,kinc)
         stop'**** umatlogi not active'

c...Kleb (fbgluev)
        else if (itype .ge. 131 .and. itype .lt. 140)   then
         npar = 31
c         CALL UMLOGK (sig,his_umat,cm,sse,spd,scd,
c     &                 rpl,hh,hh,hh,
c     &                 epsn_umat,deleps_umat,timea,dtime,tempn,dtemp,
c     &                 hh,hh,cmname,
c     &                 ndi,nshr,nstr,nhis,para,npar,
c     &                 hh,hh,pnewdt,
c     &    celent,ffn,ff,noel,npt,layer,kspt,kstep,kinc)
        stop'**** umlogk not active'

c...Multimechanis for cutting  (fblmmc)
        else if (itype .ge. 141 .and. itype .lt. 150)   then
         npar = 77
         CALL UMLMMC (sig,his_umat,cm,sse,spd,scd,
     &                 rpl,hh,hh,hh,
     &                 epsn_umat,deleps_umat,timea,dtime,tempn,dtemp,
     &                 hh,hh,cmname,
     &                 ndi,nshr,nstr,nhis,para,npar,
     &                 hh,hh,pnewdt,
     &    celent,ffn,ff,noel,npt,layer,kspt,kstep,kinc)


c..Insert plot variables
      CALL FBNORM(sig,stnorm,nstr,1)
      sigv = stnorm*(dsqrt(1.5d0))
      xJ1 = (sig(1) + sig(2) + sig(3)) / 3.d0

      nstr6 = nstr
      epsv_npo = his_umat(2*nstr6+1) 

      phas1    = his_umat(2*nstr6+7)

      epsvz_npo = his_umat(2*nstr6+10) 
      rink      = his_umat(2*nstr6+11) 
      phas_b    = his_umat(2*nstr6+12) 
      phas_a    = his_umat(2*nstr6+13)
      
      ZAB = his_umat(2*nstr6+14)
      ZAM = his_umat(2*nstr6+15)

c....Energy
      energy_npo = his_umat(2*nstr6+16)
      if (energy_npo .gt. 0.d0)  then 
          energy_npo = energy_npo
      endif
	  
c...Versagenskriterium 
      damkrit    = his_umat(2*nstr6+17)
      Xi         = 0.d0
      doteps_dev = 0.d0


      epsx  = 0.d0  ! eps(1)
      gamma = 0.d0  ! eps(4)

      
      CALL FBMMC_IP (plotv ,nplotv ,sig    ,detff  ,sigv    ,
     &               nstr  ,epsx   ,gamma  ,epsv_npo,
     &               epstw ,epstk  ,phas1 ,temp, phas_b, rink,
     &               phas_a ,energy_npo ,damkrit,Xi,doteps_dev)



cc     stop'**** umlmmc not active'

        else
           write(jfile,fmt='('' **** fbmatn: itype = '',i4,
     &       '' not implemented for log*'')')itype
           stop'**** fbmatn: itype  not implemented for umat'
        endif



c--------------------------------------------------
c....Asymmetric creep
c--------------------------------------------------
      else if (imate .eq. 1016)    then
         npar = 23
c          CALL UMATGLFI (sig,his_umat,cm,sse,spd,scd,
c     &                 rpl,hh,hh,hh,
c     &                 epsn_umat,deleps_umat,timea,dtime,tempn,dtemp,
c     &                 hh,hh,cmname,
c     &                 ndi,nshr,nstr,nhis,para,npar,
c     &                 hh,hh,pnewdt,
c     &    celent,ffn,ff,noel,npt,layer,kspt,kstep,kinc)
        stop'**** umatglfi not active'


c--------------------------------------------------
c....set-routines
c--------------------------------------------------
      else if (imate .eq. 1018)    then

      itype = int(para(1))
c...trip (20.03.08)
        if (itype .ge. 101 .and. itype .lt. 110)   then
         npar = 25
c         CALL UMATSETR (sig,his_umat,cm,sse,spd,scd,
c     &                 rpl,hh,hh,hh,
c     &                 epsn_umat,deleps_umat,timea,dtime,tempn,dtemp,
c     &                 hh,hh,cmname,
c     &                 ndi,nshr,nstr,nhis,para,npar,
c     &                 hh,hh,pnewdt,
c     &    celent,ffn,ff,noel,npt,layer,kspt,kstep,kinc)
         stop'**** umatsetr not active'

        else
           write(jfile,fmt='('' **** fbmatn: itype = '',i4,
     &       '' not implemented for log*'')')itype
           stop'**** fbmatn: itype  not implemented for umat'
        endif





c--------------------------------------------------
c....
c--------------------------------------------------
      else
           write(jfile,fmt='('' **** fbmatn: imateh = '',i4,
     &       '' not implemented'')')imateh
           stop'**** fbmatn: imateh  not implemented for umat'
      endif


      if (pnewdt .lt. 1.d0)  then
          ifail = 1
      else
          ifail = 0
      endif
      jfile = jfileh

      if (ifail .eq. 0)
     & CALL FBMATN_UMAT (imate,nstr, sig, cm, his2, his_umat,
     &                        nhis, nplotv, plotv,detff)


      return


c--------------------------------------------------------
c....vumat routines
c--------------------------------------------------------
 1500 continue

c
c    ieltyp = 1: Volelement
c           = 2: Interfaceelement
c           = 3: 2-d Element
c



      nblock = 1
      ndir   = 3
cc    if (nstr .eq. 4) then
cc        nshr = 1
cc    else if (nstr .eq. 6)  then
cc        nshr = 3
cc    else if (nstr .eq. 3)  then
cc        nshr = 3     !  Plane stress

      if (iptyp .eq. 1) then
          nshr = 1   ! Plane stress
          ndir = 2     
      else if (iptyp .eq. 2)  then
cc        nshr = 1   ! Plane strain
cc        ndir = 2     
cc Fuer ablmmc
          nshr = 1
          ndir = 3
          ieltyp  = 3 
      else if (iptyp .eq. 3)  then
          nshr = 1   ! Axi
          ndir = 3     
          ieltyp  = 3 
      else if (iptyp .eq. 4)  then
          nshr = 3   ! 3d
          ndir = 3     
          ieltyp  = 1
      else
          stop '**** fbmatl: iptyp not to identified'
      endif


       if (ieltyp .eq. 1)  then 

c...Vol-element fuer 3-dimension
c
c        | 1  4  9 |
c   F =  | 7  2  5 |
c        | 6  8  3 |
c
      km = 1
      defgradNew(km,1) = ff(1)
      defgradNew(km,7) = ff(2)
      defgradNew(km,6) = ff(3)

      defgradNew(km,4) = ff(4)
      defgradNew(km,2) = ff(5)
      defgradNew(km,8) = ff(6)

      defgradNew(km,9) = ff(7)
      defgradNew(km,5) = ff(8)
      defgradNew(km,3) = ff(9)


      defgradOld(km,1) = ffn(1) 
      defgradOld(km,7) = ffn(2)
      defgradOld(km,6) = ffn(3)

      defgradOld(km,4) = ffn(4)
      defgradOld(km,2) = ffn(5)
      defgradOld(km,8) = ffn(6)

      defgradOld(km,9) = ffn(7)
      defgradOld(km,5) = ffn(8)
      defgradOld(km,3) = ffn(9)


c...Interface-element 
      else if (ieltyp .eq. 2) then 

        stop '---- FBMATN: ieltyp eq 2 erfordert strech '
c...2-dim element 
      else if (ieltyp .eq. 3) then 
c
c        | 1  4    |
c   F =  | 5  2    |
c        |       3 |
c
      km = 1
      defgradNew(km,1) = ff(1)
      defgradNew(km,5) = ff(2)

      defgradNew(km,4) = ff(4)
      defgradNew(km,2) = ff(5)

      defgradNew(km,3) = ff(9)


      defgradOld(km,1) = ffn(1) 
      defgradOld(km,5) = ffn(2)

      defgradOld(km,4) = ffn(4)
      defgradOld(km,2) = ffn(5)

      defgradOld(km,3) = ffn(9)


      endif
     	  

c..Erfordert F=RU Zerlegung

cc    stretchNew(km,1) = ff(1)
cc    stretchNew(km,2) = ff(2)
cc    stretchNew(km,3) = ff(3)
cc    stretchNew(km,4) = ff(4)
cc    stretchNew(km,5) = ff(5)
cc    stretchNew(km,6) = ff(6)

cc    stretchOld(km,1) = ffn(1)
cc    stretchOld(km,2) = ffn(2)
cc    stretchOld(km,3) = ffn(3)
cc    stretchOld(km,4) = ffn(4)
cc    stretchOld(km,5) = ffn(5)
cc    stretchOld(km,6) = ffn(6)



cc    nstatev = nhis - nstr   ! stressOld ist in his gespeichert !!
      nstatev = nhis          ! es wird ff gespeichert  
      nfieldv  = 0
cc    nprops   = 31 !  npar
      lanneal = 0
cc    stepTime = - dtime
cc    totalTime = - dtime   ! not existing
      dt        = dtime
      tempOld(1)= tempn
      tempNew(1)= temp

      if (jsw .gt. 3) then
          do i = 1,nstr
cc           deleps_umat(i) = eps(i) - epsn(i)
cc           epsn_umat(i)   = epsn(i)
          enddo

c....ABAQUS needs engineering strains
c....Therefore:; convert tensor strain to engineering strain
cc        do i = 4,nstr
cc           deleps_umat(i) = 2.d0*deleps_umat(i)
cc           epsn_umat(i)   = 2.d0*epsn_umat(i)
cc        enddo
      endif

      jfileh = jfile

c...Dummy
      enerInternOld(1) = 0.d0
      enerInelasOld(1) = 0.d0

    
      if (nhis .gt. 50)   stop'**** nhis_vumat zu klein'
      ifail = 0     
      imateh = imate - 2000


      goto (2001,2001,2001,2001,2005,2001,2001,2001,2001,2001,
     &      2001,2001,2001,2001,2001,2001,2001,2001,2001,2001,
     &      2001,2001,2001,2001,2001,2001,2001,2001,2001,2001,
     &      2001,2001,2001,2001,2001,2001,2001,2001,2001,2001,
     &      2001,2001,2001,2001,2001,2001,2001,2001,2001,2001,
     &      2001,2001,2001,2001,2001)  imateh

c--------------------------------------------------------
c....LOG routines
c--------------------------------------------------------
 2005 continue

      itype = int(para(1))

c...Kleb (fbgluev) 

        if (itype .ge. 131 .and. itype .lt. 140)   then
         npar = 31
         nprops = npar


c..Fuer Zufallsgenerator 
        do i=1,10
           cm(i) = i
        enddo

C      CALL VULOGK (
CC Read only (unmodifiable) variables
C     1     nblock, ndir, nshr, nstatev, nfieldv, nprops , lanneal,
Ccc   2     stepTime, totalTime, dt, cmname    , coordMp, charLength,
C     2     stepTime, totalTime, dt, vum_cmname, cm     , hh,
Ccc   3     props, density, strainInc  , relSpinInc,
C     3     para , hh     , deleps_umat, hh        ,
Ccc   4     tempOld, stretchOld, defgradOld, fieldOld,
C     4     tempOld, epsn_umat , defgradOld , hh      ,
Ccc   5     stressOld, stateOld, enerInternOld, enerInelasOld,
C     5     his(nstatev+1) , his    , enerInternOld, enerInelasOld,
Ccc   6     tempNew, stretchNew, defgradNew, fieldNew,
C     6     tempNew, hh        , defgradNew, hh      ,
CC Write only (modifiable) variables
Ccc    7     stressNew, stateNew, enerInternNew, enerInelasNew)
C     7     sig      , his2    , enerInternNew, enerInelasNew)

      stop'**** fbmatn: vulogk  not active'
      do istr = 1,nstr
         his2(nstatev + istr) = sig(istr)
      enddo
    
      jfile = jfileh

      goto 1700 




c...Multimechanis for cutting  (fblmmc)
        else if (itype .ge. 141 .and. itype .lt. 150)   then
         npar = 77
         nprops = npar

      CALL VULMMC (
C Read only (unmodifiable) variables
     1     nblock, ndir, nshr, nstatev, nfieldv, nprops , lanneal,
cc   2     stepTime, totalTime, dt, cmname    , coordMp, charLength,
     2     stepTime, totalTime, dt, vum_cmname, cm     , hh,
cc   3     props, density, strainInc  , relSpinInc,
     3     para , hh     , deleps_umat, hh        ,
cc   4     tempOld, stretchOld, defgradOld, fieldOld,
     4     tempOld, epsn_umat , defgradOld , hh      ,
cc   5     stressOld, stateOld, enerInternOld, enerInelasOld,
     5     his(nstatev+1) , his    , enerInternOld, enerInelasOld,
cc   6     tempNew, stretchNew, defgradNew, fieldNew,
     6     tempNew, hh        , defgradNew, hh      ,
C Write only (modifiable) variables
cc    7     stressNew, stateNew, enerInternNew, enerInelasNew)
     7     sig      , his2    , enerInternNew, enerInelasNew)

cc    stop'**** fbmatn: vulmmc  not active'
      do istr = 1,nstr
         his2(nstatev + istr) = sig(istr)
      enddo

    
      jfile = jfileh


c..Insert plot variables
      CALL FBNORM(sig,stnorm,nstr,1)
      sigv = stnorm*(dsqrt(1.5d0))
      xJ1 = (sig(1) + sig(2) + sig(3)) / 3.d0

      epsv_npo = his2(2*nstr+1) 

      phas1    = his2(2*nstr+7)

      epsvz_npo = his2(2*nstr+10) 
      rink      = his2(2*nstr+11) 
      phas_b    = his2(2*nstr+12) 
      phas_a    = his2(2*nstr+13)
      
      ZAB = his2(2*nstr+14)
      ZAM = his2(2*nstr+15)

c....Energy
      energy_npo = his2(2*nstr+16)
c...Versagenskriterium 
      damkrit    = his2(2*nstr+17)


      epsx  = 0.d0  ! eps(1)
      gamma = 0.d0  ! eps(4)
      Xi    = 0.d0
      doteps_dev    = 0.d0
      
      CALL FBMMC_IP (plotv ,nplotv ,sig    ,detff  ,sigv    ,
     &               nstr  ,epsx   ,gamma  ,epsv_npo,
     &               epstw ,epstk  ,phas1 ,temp, phas_b, rink,
     &               phas_a ,energy_npo ,damkrit,Xi,doteps_dev)


      goto 1700 


      endif

 1700 continue

cc    if (pnewdt .lt. 1.d0)  then
cc        ifail = 1
cc    else
cc        ifail = 0
cc    endif
cc    jfile = jfileh

      if (ifail .eq. 0)
     & CALL FBMATN_VUMAT (imate,nstr, sig, cm, his2, his_umat,
     &                         nhis, nplotv, plotv,detff)

      return 

c--------------------------------------------------------
c....stop
c--------------------------------------------------------

 2001 continue
          stop '**** fbmatn: imate for uvmat is wrong'


      end





      SUBROUTINE FBMATN_UMAT (imate,nstr, sig, cm, his2, his_umat,
     &                        nhis, nplotv, plotv,detff)
c***********************************************************************
c     modify umat results for ina
c       (c) R. Mahnken                          Apr 20, 04
c       last modified                           Apr 20, 04
c***********************************************************************
      implicit double precision (a-h,o-z)
      dimension  sig(nstr), cm(nstr,nstr),
     &           his2(nhis), his_umat(nhis),  plotv(nplotv)
      INCLUDE 'iofile.inc'


      do i = 1,nhis
         his2(i) = his_umat(i)
      enddo
cc    do i = 1,nplotv
cc       plotv(i) = 0.d0
cc    enddo


c...Convert umat results to feap results

      kjau = 21


c... Berueccksichtigung der Jaumann rate
      if (kjau .gt. 1)  then
           cm(1,1) =  cm(1,1) - 2.d0*sig(1)
           cm(2,2) =  cm(2,2) - 2.d0*sig(2)
           cm(3,3) =  cm(3,3) - 2.d0*sig(3)

           cm(4,4) =  cm(4,4) - (sig(1)+sig(2))/2.d0

           cm(1,4) =  cm(1,4) - sig(4)
           cm(4,1) =  cm(4,1) - sig(4)
           cm(2,4) =  cm(2,4) - sig(4)
           cm(4,2) =  cm(4,2) - sig(4)

           if (nstr .gt. 4) then
             cm(5,5) =  cm(5,5) - (sig(1)+sig(3))/2.d0
             cm(6,6) =  cm(6,6) - (sig(2)+sig(3))/2.d0
             cm(1,5) =  cm(1,5) - sig(5)
             cm(5,1) =  cm(5,1) - sig(5)
             cm(2,6) =  cm(2,6) - sig(6)
             cm(6,2) =  cm(6,2) - sig(6)

             cm(3,5) =  cm(3,5) - sig(5)
             cm(3,6) =  cm(3,6) - sig(6)
             cm(5,3) =  cm(5,3) - sig(5)
             cm(6,3) =  cm(6,3) - sig(6)

             cm(4,5) =  cm(4,5) - sig(6)/2.d0
             cm(4,6) =  cm(4,6) - sig(5)/2.d0
             cm(5,4) =  cm(5,4) - sig(6)/2.d0
             cm(6,4) =  cm(6,4) - sig(5)/2.d0

             cm(5,6) =  cm(5,6) - sig(4)/2.d0
             cm(6,5) =  cm(6,5) - sig(4)/2.d0
           endif
      endif


c... Vertauschen der 5. und 6. Spalte

      if (kjau .gt. 10 .and. nstr .gt. 4)  then
           cmij = sig(5)
           sig(5) = sig(6)
           sig(6) = cmij
      endif


      if (kjau .gt. 20 .and. nstr .gt. 4)  then
           do i = 1,4
             cmij    = cm(i,5)
             cm(i,5) = cm(i,6)
             cm(i,6) = cmij
             cmij    = cm(5,i)
             cm(5,i) = cm(6,i)
             cm(6,i) = cmij
           enddo

           cmij    = cm(5,6)
           cm(5,6) = cm(6,5)
           cm(6,5) = cmij
       endif



      ltes = 0
      do istr=1,nstr
         if (ltes .eq. 5)
     &   write(jfile,1001)(cm(istr,j), j = 1,nstr)
      enddo
 1001      format ('cm     = ',6e14.6)


c...Convert  Cauchy sig to Kirchhoff stress
      do i = 1,nstr
         sig(i) = sig(i)*detff
      do j = 1,nstr
         cm(i,j) = cm(i,j)*detff
      enddo
      enddo

      return



      end



      SUBROUTINE FBMATN_VUMAT (imate,nstr, sig, cm, his2, his_umat,
     &                        nhis, nplotv, plotv,detff)
c***********************************************************************
c     modify umat results for ina
c       (c) R. Mahnken                          Apr 20, 04
c       last modified                           Apr 20, 04
c***********************************************************************
      implicit double precision (a-h,o-z)
      dimension  sig(nstr), cm(nstr,nstr),
     &           his2(nhis), his_umat(nhis),  plotv(nplotv)
      INCLUDE 'iofile.inc'


      do i = 1,nhis
cc       his2(i) = his_umat(i)
      enddo
cc    do i = 1,nplotv
cc       plotv(i) = 0.d0
cc    enddo


c...Convert umat results to feap results

      kjau = -21


c... Beruecksichtigung der Jaumann rate
      if (kjau .gt. 1)  then
           cm(1,1) =  cm(1,1) - 2.d0*sig(1)
           cm(2,2) =  cm(2,2) - 2.d0*sig(2)
           cm(3,3) =  cm(3,3) - 2.d0*sig(3)

           cm(4,4) =  cm(4,4) - (sig(1)+sig(2))/2.d0

           cm(1,4) =  cm(1,4) - sig(4)
           cm(4,1) =  cm(4,1) - sig(4)
           cm(2,4) =  cm(2,4) - sig(4)
           cm(4,2) =  cm(4,2) - sig(4)

           if (nstr .gt. 4) then
             cm(5,5) =  cm(5,5) - (sig(1)+sig(3))/2.d0
             cm(6,6) =  cm(6,6) - (sig(2)+sig(3))/2.d0
             cm(1,5) =  cm(1,5) - sig(5)
             cm(5,1) =  cm(5,1) - sig(5)
             cm(2,6) =  cm(2,6) - sig(6)
             cm(6,2) =  cm(6,2) - sig(6)

             cm(3,5) =  cm(3,5) - sig(5)
             cm(3,6) =  cm(3,6) - sig(6)
             cm(5,3) =  cm(5,3) - sig(5)
             cm(6,3) =  cm(6,3) - sig(6)

             cm(4,5) =  cm(4,5) - sig(6)/2.d0
             cm(4,6) =  cm(4,6) - sig(5)/2.d0
             cm(5,4) =  cm(5,4) - sig(6)/2.d0
             cm(6,4) =  cm(6,4) - sig(5)/2.d0

             cm(5,6) =  cm(5,6) - sig(4)/2.d0
             cm(6,5) =  cm(6,5) - sig(4)/2.d0
           endif
      endif


c... Vertauschen der 5. und 6. Spalte

      if (kjau .gt. 10 .and. nstr .gt. 4)  then
           cmij = sig(5)
           sig(5) = sig(6)
           sig(6) = cmij
      endif


      if (kjau .gt. 20 .and. nstr .gt. 4)  then
           do i = 1,4
             cmij    = cm(i,5)
             cm(i,5) = cm(i,6)
             cm(i,6) = cmij
             cmij    = cm(5,i)
             cm(5,i) = cm(6,i)
             cm(6,i) = cmij
           enddo

           cmij    = cm(5,6)
           cm(5,6) = cm(6,5)
           cm(6,5) = cmij
       endif



      ltes = 0
      do istr=1,nstr
         if (ltes .eq. 5)
     &   write(jfile,1001)(cm(istr,j), j = 1,nstr)
      enddo
 1001      format ('cm     = ',6e14.6)


c...Convert  Cauchy sig to Kirchhoff stress
      do i = 1,nstr
         sig(i) = sig(i)*detff
      do j = 1,nstr
         cm(i,j) = cm(i,j)*detff
      enddo
      enddo

      return



      end



