C**C*DECK FBKINAD
Cx    VERZEICHNIS:        FEAP/FEABA
c********************************************************************
      SUBROUTINE FBKINAD (jsw,imate,incr,isym,nhis,nhis3,iptyp,
     &                 nstrn,nq,npvpf5,tpvpf,
     &                 para,npar,eps,epsn,
     &                 his1,his2,plotv,nplotv,
     &                 sig_k,cm,ifail,dtime,timef,temp,tempn,
     &                 npar_act,kpar,his3,dksig,dk_eps,dk_epsn,
     &                 energy, imix, sigvol, xc, dksigvol,
     &                 verbsgp,ndm,lpv,ffn,iffn,
     &                 fmic2 ,ct21, ct32,  nmicf)  ! Micro-morph, Oktober 21)
c********************************************************************
c
c     Driver routine damage model for glassy polymers
c
c             ------   imate = 59 (FBKINAD-3)   ------
c
c     (c) Ayoub Hamdoun         (Paderborn)        November 2023
c
c
c
c
c
c      jsw = 1: read INPUT DATA
c      jsw = 2: prepare for iteration
c      jsw = 3: prepare for plot variables
c      jsw = 4: compute stresses and tangent
c      jsw = 5: compute partial derivative of stresses
c      jsw = 6: compute total derivative of history sensitivities
c
c********************************************************************
c     Subroutines:
c     FBKINAD_ite:         Nonlinear Iteration
c     FBKINAD_res:         Residual and Jacobian for local iteration
c     FBKINAD_jac:         Numerical determination of Jacobian (not used)
c     FBKINAD_in:          prepare for feap-routine
c     FBKINAD_pp:          prepare for plot variables
c     FBKINAD_ip:          insert plot variables
c
c     Functions:
c     FBKINAD_norm:        calcutates norm of tensor
c     FBKINAD_dot:         calcutates inner product of two tensors
c     FBKINAD_mult:        multiplies two tensors A * B = C
c     FBKINAD_3tr:         calculates the trace of A, B and C
c
c********************************************************************
      implicit double precision (a-h,o-z)
      common /kiofile/ifile,jfile
      parameter (nparh=37)
      dimension eps(*),epsn(*),his1(*),his2(*),
     &          para(*),cm(*),plotv(*),sig_k(*), energy(*), verbsgp(*),
     &          ffn(*), timef(2)
      dimension  kpar(*),his3(*),dksig(*),dk_eps(*),dk_epsn(*),
     &           dksigvol(*)
      character*10 tpvpf(*)
      dimension  fmic2(*), ct21(*), ct32(*)  ! Micromorph Hamdoun 21


      goto  (1,1,3,4,5,5)  jsw
c**********************
c....read input data
c**********************
 1    continue
      if (jsw .eq. 1) npar=nparh
      CALL FBKINAD_IN(jsw,imate,para,npar,nhis,incr,nhis3,iptyp,isym,nq)
      return
c*********************************
c....prepare for plot variables
c*********************************
 3    continue
      CALL FBKINAD_PP(npvpf5,tpvpf,iptyp)
      return
c**********************************
c....compute stresses and tangent
c**********************************
 4    continue
      ifail = 0
      isym  = 1

cc    CALL FBKINAD_JAC2 (para,nparH,his1,his2,nhis,nhis3,kpar,npar_act,
      CALL FBKINAD_COM  (para,nparH,his1,his2,nhis,nhis3,
     &                eps,epsn,plotv,nplotv,sig_k,cm,ifail,nstrn,dtime,
     &                jfile ,incr,iptyp,imate,isym,temp,tempn,
     &                energy, imix, sigvol, xc,timef,
     &                verbsgp,ndm,lpv,ffn, iffn,
     &                fmic2 ,ct21, ct32,  nmicf)
      return

c*********************************
c....compute sensitivity
c*********************************
  5   continue
cc      CALL FBKINAD_P  (para,eps,epsn,his1,his2,nhis,nstrn,dtime,
cc     &     jsw ,kpar,npar_act,his3,dksig,dk_eps,nhis3,imate)

      return
      end


c******************************************************************
      SUBROUTINE FBKINAD_RES ( para ,npar_act   ,Y    ,lsw ,nstrn ,
     &                 xjac, res,res_norm,neq ,twoG ,compar,Yield,
     &                 deveps ,deveps_kme, treps, Xi,
     &                 phif ,xN ,istep , xtrnorm, dtime,
     &                 epsv_kme , st     ,stnorm ,xJ1, xJ2tr,
     &                 deps_res , deps_Y ,skal   ,h    , dY_h,
     &                 jact , deps_h, epspl_kme,
     &                 jfile    , ifail  ,detff,epsv,temp,tempn,
     &                 dotlam_kme, dotlam, Qcap_kme ,Qcap,xJ1_kme,
     &                 xJ2Inv_kme, xJ3Inv_kme,tau,
     &                 energy, imix, sigvol, xc,
     &                 verbsgp,ndm,lpv,grepsv,ffn,iffn,
     &                 NRotate,  zeta,timef, stAstnorm,
     &                 Theta, xA,epsbar,gg_kme, gg, ggLowerBound_exact,
     &                 Qcapg, fmic2,d_kme, d_iso, dotlamd_kme,
     &                 Qcad_kme, Qcad,dotlamd,dD_res)

c********************************************************************
c     For given vector Y determine:
c         lsw = -2: Jacobian and sensitivity of res wrt eps, predictor
c         lsw = -1: only residual
c         lsw =  0: only static yield FUNCTION FOR predictor
c         lsw =  1: residual and Jacobian
c         lsw =  2: Jacobian and sensitivity of res wrt eps
c         lsw =  5: Jacobian and sensitivity of res wrt kappa
c         lsw =  6: Jacobian and sensitivity of res wrt kappa and eps
c         lsw =  7: Jacobian and sensitivity of res wrt his1
c********************************************************************
      implicit double precision (a-h,o-z)
      parameter  (nparh=31,nstrh=6,neqh=2)
      common /paraxuma/ iexv, angle, i1, i2, i3, r1, r2, r3
      dimension  deveps(nstrn), deveps_kme(nstrn), para(*)
      dimension  xjac(neq,neq),Res(neq),jact(neq),
     &           st(nstrn),skal(neq),h(30),dY_h(11,neq+1),
     &           epspl_kme(nstrn),Y(neq),xN(nstrn),
     &           deps_res(neq,6+1),deps_Y(neq,nstrn+1),
     &           energy(*), verbsgp(ndm,lpv), grepsv(3),ffn(3,3),
     &           xA(nstrn),deps_dforce(6), dD_res(neq,1)
      dimension  delta_epspl(nstrh),deps_h(11,6),
     &           epspl(nstrh),s_tr(nstrh),st2(nstrh),
     &           XTR(nstrh),
     &           xJ2Inv_deps(nstrh), XTR_Y(nstrh,neqh),
     &           betas_deps(nstrh),Rfac_deps(nstrh)
      dimension  wfaci(3),  dotgampar(3), Afact(3),
     &           Hard(3), Qstar(3), g(3),
     &           Qcap0(3), h2(3), Qstar3(3), h3(3),
     &           dWi_deps(3,nstrh), Qcap(5), Qcap_kme(5),
     &           Qcad_kme(2),Qcad(2)
      dimension  stm(3,3),timef(2), fmic2(*)
      dimension  xIdev(nstrh,nstrh), dStnorm_dE(nstrh),
     &           dStnorm_tr_dE(nstrh), dDelgamma_dE(nstrh), eparNV(3)
      double precision FBKINAD_norm,FBKINAD_dot,FBKINAD_3tr,
     &             FBKINAD_STASTNORM
      data d1,d2,d3,d4/ 1.d0,2.d0,3.d0,4.d0/
      pi=dasin(1.d0)*2.d0

c... Aufruf von INA
      grepsvn = 0.d0
cc    if (ndm .gt. 0) then
      if (lpv .gt. 0) then
         grepsv(1) = verbsgp(1,nstrn+2)
         grepsv(2) = verbsgp(2,nstrn+2)
         grepsv(3) = 0.d0
         if (ndm .gt. 2) then
             grepsv(3) = verbsgp(3,nstrn+2)
         endif
         if (iffn .gt. 0)  then
           do i = 1,3
              grepsv(i) = grepsv(i) * (ffn(i,i)-1.d0)
           enddo
         endif
         do i = 1,3
          grepsvn = grepsv(i) * grepsv(i) !Keine Summe?
         enddo
         grepsvn = sqrt(grepsvn)
      endif

c...Parameters
      itype = para(1)
      if (itype .gt. 10) itype = itype-(itype/10)*10

c....Material parameter
      dotgampar(1)  = para(4)
      dotgamdparg1  = para(5)
      dotgamdparg2  = para(6)
      Afact(1)      = para(7)
      Afactd1       = para(8)
      Afactd2       = para(9)
      Hard(1)       = para(10)
      Hard(2)       = para(11)
      Qstar(1)      = para(12)
      Qcap0(1)      = para(13)
      Hardd1        = para(14)
      Hardd2        = para(15)
      Qstard        = para(16)
      etadev1       = para(19)
      etavol1       = para(20)
      etadev2       = para(21)
      etavol2       = para(22)
      fdamage01     = para(23)
      fdamage02     = para(24)




c.... material parameters
      dotgamparg  = dotgampar(1)  !  0.d0
      Qstarg      = Qstar(1)      ! 0.d0
      Qcap0g      = Qcap0(1)      ! .d0
cc    h1g         = 0.d0
      Afactg      = Afact(1)      ! 0.d0

cc    if (NRotate .ne. 1) then
        G_par   = para(2)/(d2*(d1+para(3)))
        compar  = para(2)/(d3*(d1-d2*para(3)))
        xc      = compar
        twoG    = d2*G_par

c...KINA:Y(1)
c....Unbekannte: ||Tdev||A
      stnormi = Y(1)
      stnormi = max(1.d-12,stnormi)

c...Trial stress
      do i = 1,nstrn
          s_tr(i) = twoG * (deveps(i)  - epspl_kme(i))
      enddo
      stnorm_tr  = FBKINAD_norm(s_tr,nstrn)

c...Normal vector
      if (stnorm_tr .le. 0.d0) stnorm_tr = 1.d-12
      do i = 1,nstrn
          xN(i)   = s_tr(i)/stnorm_tr
      enddo

      tau    = sqrt(3.d0/2.d0)*stnormi
      tau_tr = sqrt(3.d0/2.d0)*stnorm_tr

      xJ1 = 3.d0*compar * treps

c..KINA:
c...Predictor
          epsv  = epsv_kme
          CALL FBKINAD_CONVM(s_tr, stm, nstrn)
          stnorm = FBKINAD_norm(s_tr, nstrn)

c...Softening variable initialisieren
      if (Qcap_kme(1) .le. 1.1d-12)  then
          Qcap_kme(1) = Qcap0g
      endif

      do i = 1,3
         Qcap(i) = Qcap_kme(i)
      enddo

      delta_lam = dtime*dotlam_kme




          qint1   = delta_lam * (1.d0-Qcap_kme(1)/Qstar(1))
          qint2   = delta_lam    ! *epsvh
          Qcap(1)  =  Qcap(1) + Hard(1)*qint1
          Qcap(2)  =  Qcap(2) + Hard(2)*qint2
          gg=1.d0
          gg_kme=gg

      Qcap(1) = max(Qcap(1),0.1d0)

c--------------------------------------------
c...Residual
c--------------------------------------------

      if (abs(stnorm) .lt. 1.d-12) stnorm = stnorm_tr

      if (Qcap(1) .lt. 1d-12)  then
        write(jfile,fmt='('' FBKINAD_res: Qcap(1) = '' 4(1x,e15.6))')
     &                Qcap(1)
      endif


      Qcapg = Qcap(1) + Qcap(2)
      if (Qcapg .le. 0.d0)  then  !RM 7.9.22
          ifail = 1
          return
      endif

cc-----------------------------------------------------
      pot = 5.d0/6.d0
      tau = sqrt(3.d0/2.d0) *stnormi
      argu = -Afactg*Qcapg*(1.d0 - (tau/Qcapg)**pot)/temp
      if (argu .gt. 0) then
          argu = argu
      endif
      if (tau .gt. Qcapg) then
          argu = argu
      endif

      CALL FBKINAD_EXP(argu,fexp,fexps)

      dotlam    = dotgamparg*fexp
      delgamma  = dtime*dotlam
      delgammas = dtime*dotgamparg*fexps

cccc------------------------------------------------------------
cc damage Hamdoun 2023
c-----------------------------------------------------------
c... Zug und Druck
          NW         = 2
          xJ2Inv_kme = max(1.d-12,xJ2Inv_kme)
          Xi         = xJ3Inv_kme/(xJ2Inv_kme**1.5d0)
          Xifact     = 27.d0**(1.d0/2.d0)/2.d0
          Xi         = Xi * Xifact

          wfaci(1) = 0.5d0*(1.d0 + Xi)
          wfaci(2) = 0.5d0*(1.d0 - Xi)




          etadev = etadev1*wfaci(1)+etadev2*wfaci(2)



          etavol = etavol1*wfaci(1)+etavol2*wfaci(2)

c---------------------------------------------
c     Damage softening/ Hardening evolution
c---------------------------------------------
      d_iso = Y(2)
      d_iso = max(1.d-12,d_iso)

      if (d_iso .gt. 0.188246d-1) then
      atest = 1.0
      endif

      hardmic =fmic2(3)
      thta = fmic2(2)
ccccc
      epsipara = 1.d-05
cc degradation function fdev
      argu1 = -etadev*d_iso
      CALL FBKINAD_EXP(argu1,fdev,fdevs)

      fdevs = fdev
      fdev = (fdevs + epsipara)/ (1.d0+epsipara)
cc degradation function fvol
      argu2 =  -etavol*d_iso
      CALL FBKINAD_EXP(argu2,fvol,fvols)
c      fvol= 0.d0
cc first and second derivitive of fdev
      dfdev1 = (-etadev*fdevs)/(1.d0+epsipara)
      dfdev2 = ((etadev**2.d0)*fdevs)/(1.d0+epsipara)

cc derivitve of inverse of fdev
      dfdev3 = (1.d0+epsipara)*etadev*fdevs/(fdevs + epsipara)**2.d0
cc first and second derivitive of fvol
      dfvol1 = -etavol * fvol
      dfvol2 = (etavol**2.d0) * fvol

cc damage driving force/ thta id the additional degree of freedom
      fdamage=-dfdev1*G_par*((stnormi/twoG)**2.d0)
     & -dfvol1*(compar/2.d0) * (treps**2.d0)
     &  +hardmic*(thta-d_iso)
ccccccccccccccccccccccccccccccccccc

      fdamage0 = fdamage01*wfaci(1)+fdamage02*wfaci(2)

c...Softening variable initialisieren
      if (Qcad_kme(1) .le. 1.1d-12)  then
          Qcad_kme(1) = fdamage0
      endif

      do i = 1,2
         Qcad(i) = Qcad_kme(i)
      enddo

      delta_lamd = dtime*dotlamd_kme

c...Explicit update of Qcad  variable
      Qstard= 12.d0
      Hardd1= 0.d0
      Hardd2= 100.d0
      qintd1   = delta_lamd * (1.d0-Qcad_kme(1)/Qstard)
      qintd2   = delta_lamd
      Qcad(1)  =  Qcad(1) + Hardd1*qintd1
      Qcad(2)  =  Qcad(2) + Hardd2*qintd2
      Qcadg= Qcad(1) + Qcad(2)

      if (fdamage .le. 0.d0) then
      fdamage = 1.d-12
      endif



      dotgamdparg= dotgamdparg1*wfaci(1)+dotgamdparg2*wfaci(2)



      Afactd= Afactd1*wfaci(1)+Afactd2*wfaci(2)

      potd = 5.d0/6.d0
      argud = -Afactd*Qcadg*(1.d0 -(fdamage/Qcadg)**potd)/temp

      CALL FBKINAD_EXP(argud,fexd,fexsd)

      dotlamd    = dotgamdparg*fexd
      delgammad  = dtime*dotlamd





c------------------------------------------------------------
c... Update der Variablen die von delgamma abhaenngen
c------------------------------------------------------------
      if ( abs(tau) .gt. 1.d-12 .and. abs(stnorm_tr) .gt. 1.d-12 ) then
        stnorm=tau/tau_tr*stnorm_tr
      else
        stnorm = 0.d0
      end if



      argu_x =  Afact(1) * Qcapg
      argu_x =  argu_x * pot*(tau/Qcapg)**(pot-1.d0)
      argu_x =  argu_x * sqrt(3.d0/2.d0)/(temp*Qcapg)
      delgamma_x = delgammas*argu_x

      if (Qcapg .gt. 50.d0) then
      a=3
      endif

c------------------------------------------------------------
cd...Residuum r[||Tdev||]
c------------------------------------------------------------
       res(1) = -stnormi + stnorm_tr
     & - twoG*sqrt(3.d0/2.d0)*pot*((tau/Qcapg)**(pot-1.d0))*
     & (delgamma/fdev)
c------------------------------------------------------
c  res1 = resp & Y1= ||Tdeveffect|| & dres1_dY1= = xj_11
cc --------------------------------------------------------

      dres1_dY1= -1.d0- twoG*sqrt(3.d0/2.d0)*pot*
     & ((tau/Qcapg)**(pot-1.d0))*(delgamma_x/fdev)
     &- twoG*(3.d0/2.d0)*pot*(pot-1.d0)*
     & ((tau/Qcapg)**(pot-2.d0))*(delgamma/(fdev*Qcapg))
cc--------------------------------------------------
c drp_dY2 with Y2= diso
c----------------------------------------------------
      dres1_dY2= - twoG*sqrt(3.d0/2.d0)*pot*
     & ((tau/Qcapg)**(pot-1.d0))*delgamma*dfdev3


c------------------------------------------------------------
cd...Residuum r[||dellamd||] for damage part
c------------------------------------------------------------
      res(2)=  d_iso- d_kme - delgammad * potd
     &  * ((fdamage/Qcadg)**(potd-1.d0))


c------------------------------------------------------
c   derivitive of Yd with respect to ||Tdeveff||
c------------------------------------------------------
      dYd_dTdev= -dfdev1*(stnormi/twoG)

c------------------------------------------------------
c    derivitive of Yd with respect to diso
c------------------------------------------------------
      dYd_dd= -dfdev2*G_par*((stnormi/twoG)**2.d0)
     & -dfvol2*(compar/2.d0) * (treps**2.d0)
     &  -hardmic

c------------------------------------------------------
c   derivitive of delgamd with respect to Yd
c------------------------------------------------------
      delgammad_dYd= delgammad*(Afactd/temp)*potd*
     & ((fdamage/Qcadg)**(potd-1.d0))

c------------------------------------------------------
c  derevtive of rd with respect to delgamad
c------------------------------------------------------
      drd_delgamd = -potd*((fdamage/Qcadg)**(potd-1.d0))

c------------------------------------------------------
c  derevtive of rd with respect to Yd
c------------------------------------------------------
      drd_Yd = -delgammad*(potd/Qcadg)*(potd-1.d0)*
     &((fdamage/Qcadg)**(potd-2.d0))


c-------------------------------------------------------
c--- dres2_dY1 : deirvitive of rd with respect to ||Tdeveffect||
c--------------------------------------------------------
      dres2_dY1= drd_delgamd*delgammad_dYd*dYd_dTdev
     & + drd_Yd*dYd_dTdev


c-------------------------------------------------------
c--- dres2_dY2: deirvitive of rd with respect to diso
c--------------------------------------------------------
cc

      dres2_dY2= 1.d0+ drd_delgamd*delgammad_dYd*dYd_dd
     & + drd_Yd*dYd_dd



c



c------------------------------------------------------------
c... Jacobian
c------------------------------------------------------------


c---------------------
      h(1) = delgamma_x
c      h(2) = xj
      h(3) = stnorm_tr
c-------------- damage part for tagent moduli
      h(5) = fdev
      h(6) = fvol
      h(8) = etadev
      h(9) = etavol
      h(11)= d_iso

      h(13)= fdamage
      h(14)= Qcadg
      h(15)= dfdev1
      h(16)= dfvol1
      h(17)= epsipara
      h(18)= fdevs


cc    res(1) = delgamma
cc    xj = delgamma_x

c---------------------
c+++test
c--------------------
cc    res(1) =  phie1



c...Test von delta_etr/|delta_etr|
      CALL FBKINAD_PZEROD(xjac,neq*neq)

c        xjac(1,1) = xj
c-----------------------------------------------
c----------- javobien  2*2
c-----------------------------------------------
      xjac(1,1) =  dres1_dY1
      xjac(1,2) =  dres1_dY2
      xjac(2,1) =  dres2_dY1
      xjac(2,2) =  dres2_dY2

c...Scaling
      do i = 1,neq
      do j = 1,neq
          xjac(i,j) = xjac(i,j)/skal(i)
      enddo
      enddo

c---------------------------------------------
c... norm of residual
c---------------------------------------------
      res_norm = 0.d0
      do j=1,neq
         if (jact(j) .gt. 0) res_norm = res_norm+ res(j)*res(j)
      end do
      res_norm = dsqrt(res_norm)

c----------------------------------------------------------------
c....deps_res
c----------------------------------------------------------------

      if (abs(lsw) .eq. 2 .or. lsw .eq. 6)   then

        CALL FBKINAD_PZEROD(deps_res,(nstrn+1)*neq)

        CALL FBKINAD_PZEROD(deps_dforce, 6)

        dD_res(1,1) = 0.d0
        dD_res(2,1) = 0.d0

cccccc derivitive of damage driving force with respect to Eps
        do i = 1,3
            deps_dforce(i) =  -dfvol1*compar*treps
         enddo

ccccccc  derivitve of rp with respect to Eps
         do i = 1,nstrn
            deps_res(1,i) = twoG*xN(i)
         enddo

ccccccc  derivitve of rd with respect to Eps
         do i = 1,3
            deps_res(2,i) = drd_delgamd*delgammad_dYd*deps_dforce(i)
     & + drd_Yd*deps_dforce(i)
         enddo


ccccc     derivitive of damage force Yd with respect to D
          dD_Yd= hardmic

ccccc    derivitve of residums with respect of non local damage variable (D in paper, add degree of of freedom)
         dD_res(2,1)= drd_delgamd*delgammad_dYd*dD_Yd
     & + drd_Yd*dD_Yd

cccccc
c...Skalierung
          do i = 1,neq
          do j = 1,nstrn + 1
              deps_res(i,j) = deps_res(i,j)/skal(i)
          enddo
          enddo
      endif
      return
      end

c********************************************************************
      SUBROUTINE FBKINAD_COM (para,npar,his1,his2,nhis,nhis3,
     &               eps,epsn,plotv,nplotv,sig_k,cm,ifail,nstrn,dtime,
     &               jfile,incr,iptyp,imate,isym,temp,tempn,
     &               energy, imix, sigvol, xc,timef,
     &               verbsgp,ndm,lpv, ffn, iffn,
     &               fmic2 ,ct21, ct32,  nmicf)
c********************************************************************
c....compute stresses and tangent
c********************************************************************
      implicit double precision (a-h,o-z)
      common /paraxuma/ iexv, angle
      parameter (nstrh=6,neq=2)
      dimension eps(nstrn),epsn(nstrn),his1(nhis),his2(nhis),
     &          para(*),cm(nstrn,nstrn),plotv(nplotv),
     &          sig_k(nstrn), energy(*), verbsgp(ndm,lpv),
     &          grepsv(3), ffn(3,3), timef(2)
      dimension deveps(nstrh),deveps_kme(nstrh),
     &          Y_his(neq),epspl(nstrh),
     &          beta_detff(nstrh),
     &          deps_Y(neq*(nstrh+1)), epspl_kme(nstrh),xA(nstrh),
     &          Qcap(5), Qcap_kme(5), Qcad_kme(2), Qcad(2)
      dimension  val(11),  epsn_1(nstrh)
      dimension  fmic2(*), ct21(*), ct32(*)  ! Micromorph Hamdoun 21


      if (iexv .eq. 100)  then
          iexvh = 999
      else if (iexv .eq. 10000)  then
          iexvh = 999
      endif

c  Testen von det(F) !! ++
cc    detff = (eps(1) + eps(2) + eps(3))
cc    if (abs(detff) .lt. 1.d-12)  detff = 1.d0
      detff = 1.d0
c-------------------------------------------
c...Prepare input data for iteration
c-------------------------------------------
      nlin   = int(para(17))
      ltes   = int(para(18))
 76   continue




      CALL FBKINAD_HIS1 (eps,epsn,his1,nhis,nstrn,neq,
     &              deveps,deveps_kme,treps,
     &              epsv_kme,Y_his,plas,epspl_kme, epspl, epsv,
     &              Qcap_kme,dotlam_kme,xJ1_kme,
     &              xJ2Inv_kme, xJ3Inv_kme,timef, para,
     &              NRotate, epsn_1, xA,gg_kme,d_kme,
     &              dotlamd_kme, Qcad_kme)

c...Tensoren evtl. drehen


      ifail =  0  ! his1(nhis)
      if (ifail .gt. 0)  goto 567
c-------------------------------------------------------------------
c...Iterative  calculation of stresses and internal varibales
c-------------------------------------------------------------------
 77   continue

cd      CALL FBKINAD_JAC    (para ,npar ,sig_k ,dtime ,cm ,
cd     &                   his1 ,nhis ,eps, epsn,
      CALL FBKINAD_STRE   (para ,npar ,sig_k ,dtime ,cm ,
     &                  nstrn,ifail,plas,Yield,
     &                  Y_his,nlin,ltes,jfile,val,detff,beta_detff,
     &                  deveps, deveps_kme, treps, Xi,
     &                  epsv_kme,epspl,sigv,
     &                  deps_Y,epspl_kme,
     &                  epsv,xJ1,xJ2,temp,tempn,
     &                 dotlam_kme, dotlam, Qcap_kme,Qcap,xJ1_kme,
     &                 xJ2Inv_kme, xJ3Inv_kme,  xJ2Inv, xJ3Inv,
     &                 energy, imix, sigvol, xc,
     &                 verbsgp,ndm,lpv,grepsv,ffn,iffn,
     &                    NRotate, zeta,timef,
     &                   Theta,xA,gg_kme, gg,
     &                  ggLowerBound_exact, Qcapg,
     &               fmic2 ,ct21, ct32,  nmicf,d_kme,d_iso,
     &               dotlamd_kme, Qcad_kme,Qcad,dotlamd)
      if (ifail .eq. 0)  then
c...Insert results into history array
          CALL FBKINAD_HIS2 (0, his1,his2 ,nhis ,nstrn,neq,
     &                      epspl,Y_his,plas,
     &                      epsv,xJ1,xJ2,Xi,Qcap,dotlam,
     &                      xJ2Inv, xJ3Inv,trepspl, para, NRotate,
     &                      epsn, epsn_1, epsv_kme,xA,gg,d_iso,
     &                      Qcad,dotlamd)
      endif

c...Write data to output file in case of failing

 567  continue
      if (ifail .gt. 0) then
          write(6,*) ifail
          ites = 0
          if (ites .gt. 1)   goto 76
cccc      iptyp = 2
          lmat  = 2
          if (incr .eq. 0) CALL FBKINAD_PZEROD(epsn,nstrn)
cc        CALL FBMATW (eps,epsn,his1,nhis,nstrn,dtime,jfile,
cc   &                 para,npar,imate,iptyp,lmat)
          ites = 0
          if (ites .gt. 0)    goto 77
ccc       if (nitvar .gt. 0)  CALL FBKINAD_PZEROD (yitvar,3)

c... Set stresses do zero
          do  i = 1, nstrn
            sig_k(i) = 0.d0
            cm(i,i)  = 0.001d0
            do  j = 1, nstrn
            if (i. ne. j) cm(i,j) = 0.0d0
          enddo
          enddo
          do ihis = 1,nhis
             his2(ihis) = his1(ihis)
          enddo
          his2(nhis) = ifail
          return
      endif




c....Insert plot variables
      epsx  = eps(1)


      gamma = 2.d0*eps(4)
      CALL FBKINAD_IP (plotv  ,nplotv  ,sig_k ,sigv   ,Yield ,
     &                nstrn  ,xJ1     ,xJ2   ,epsv   ,epsx  ,
     &                gamma  ,Qcap    ,trepspl,grepsv,
     &                zeta,Theta, para,  ggLowerBound_exact, Qcapg,
     &                eps,d_iso)

c  Testen von det(F) !! ++
      do i = 1,nstrn
      do j = 1,3
cc         cm(i,j) = cm(i,j) + beta_detff(i)
      enddo
      enddo

      isym = 0
      if (isym .gt. 0)  then
        do  i = 1, nstrn
        do  j = 1, nstrn
          xh =   0.5d0 * (cm(i,j) + cm(j,i))
          cm(j,i)   = xh
          cm(i,j)   = xh
        enddo
        enddo
      endif
      return
      end

c********************************************************************
      SUBROUTINE FBKINAD_COND (xjac, neq, ilevl,res,s)
c********************************************************************
c     condensation of  matrix
c********************************************************************
      implicit double precision (a-h,o-z)
      dimension xjac(neq,neq),res(neq),s(neq)

      if (ilevl .eq. 1)   then
           xjj = xjac(1,1)
      else if (ilevl .eq. 2)   then
           xjj = xjac(2,2) - xjac(2,1)*xjac(1,2)/xjac(1,1)
      else if (ilevl .eq. 3)   then
           Det = xjac(1,1)*xjac(2,2) - xjac(1,2)*xjac(2,1)
           if (Det .eq. 0.d0)  stop '**** FBdl_cond: Det = 0'
           x1  = (xjac(1,3)*xjac(2,2)-xjac(2,3)*xjac(1,2))/Det
           x2  = (xjac(2,3)*xjac(1,1)-xjac(1,3)*xjac(2,1))/Det
           xjj = xjac(3,3) - xjac(3,1)*x1-xjac(3,2)*x2
      endif
           if (abs(xjj) .lt. 1.d-12 ) then
               xjj = 1.d0
           endif
           s(ilevl) = res(ilevl)/xjj
      return
      end


c*******************************************************************
      SUBROUTINE FBKINAD_INV (sig, nstrn,  xJ2Inv,  xJ3Inv)
c********************************************************************
c     compute 2nd and 3rd invariant
c********************************************************************
      implicit double precision (a-h,o-z)
      parameter (nstrh=6)
      dimension  sig(nstrn), st(nstrh)
      double precision FBKINAD_norm,FBKINAD_dot,FBKINAD_3tr


       trace = sig(1) + sig(2) + sig(3)

       do i = 1,3
          st(i) = sig(i) - trace/3.d0
       enddo
       do i = 4,nstrn
          st(i) = sig(i)
       enddo

       stnorm  = FBKINAD_norm(st,nstrn)
       stnorm2 = stnorm*stnorm
       xJ2Inv =  stnorm2/2.d0
       xJ3Inv =  FBKINAD_3tr(st,st,st,nstrn)/3.d0

      return
      end

c*******************************************************************
      SUBROUTINE FBKINAD_STRE (para ,npar ,sig_k ,dtime ,cm ,
     &                  nstrn,ifail,plas,Yield,
     &                  Y_his,nlin,ltes,jfile,val,detff,beta_detff,
     &                  deveps,deveps_kme, treps, Xi,
     &                  epsv_kme,epspl,sigv,
     &                  deps_Y,epspl_kme,
     &                  epsv,xJ1,xJ2,temp,tempn,
     &                 dotlam_kme, dotlam, Qcap_kme ,Qcap,xJ1_kme,
     &                 xJ2Inv_kme, xJ3Inv_kme, xJ2Inv, xJ3Inv,
     &                 energy, imix, sigvol, xc,
     &                 verbsgp,ndm,lpv,grepsv,ffn,iffn,
     &                    NRotate,  zeta,timef,Theta,xA,gg_kme, gg,
     &                  ggLowerBound_exact, Qcapg,
     &                 fmic2 ,ct21, ct32,  nmicf,d_kme,d_iso,
     &                  dotlamd_kme, Qcad_kme, Qcad,dotlamd)
c********************************************************************
c     compute stresses and tangent moduli
c     itype = 1:  linear and kinematic  hardening
c********************************************************************
      implicit double precision (a-h,o-z)
      parameter (neq=2,nparh=31, nstrh=6)
      dimension  para(*),sig_k(nstrn),cm(nstrn,nstrn),
     &           deveps(nstrn), deveps_kme(nstrn),
     &           Y_his(neq),epspl(nstrn),
     &           beta_detff(nstrn),xA(nstrn),
     &           deps_Y(neq,nstrn+1),epspl_kme(nstrn),
     &           val(11), energy(*),verbsgp(ndm,lpv),grepsv(3),ffn(3,3),
     &           Qcap(5), Qcap_kme(5),Qcad_kme(2), Qcad(2)
      dimension  st(nstrh), skal(neq),deps_res(neq*(nstrh+1)),
     &           xN(nstrh), Y_his2(neq)
      dimension  xjac(neq,neq),res(neq),y(neq),
     &           jact(neq),
     &           h(30),dY_h(11,neq+1),deps_h(11,6),
     &           Y_max(neq),Y_min(neq)
      dimension  timef(*)
      dimension  fmic2(*), ct21(*), ct32(*)   ! Micromorph Hamdoun 21

      data d1,d2,d3/1.d0,2.d0,3.d0/
      data Y_max/  1.d14, 1.d14  /
      data Y_min/  0.d0,0.d0 /
cc    data Y_min/ -1.1d0    ,-1.d16/

 77   continue

c...Gradient aus verbesserten Spannungen

      CALL PZEROD (grepsv,3)
      grepsvh = 0.d0

      CALL FBKINAD_PZEROD (beta_detff,nstrn)
      do ieq = 1,neq
         skal(ieq) = 1.d0
         jact(ieq) = 1
      enddo

c....unknowns y and search direction

c**********************
c....Check predictor
c**********************
      lsw = 0
c...Starting value
      do i = 1,neq
         Y_his2(i) = min(Y_max(i),max(Y_his(i),Y_min(i)))
      enddo
c      Y_his(1)  = 0.d0
c      Y_his(2)  = 0.d0
      istep = 1
      CALL FBKINAD_RES (para ,npar  ,Y_his2 ,lsw ,nstrn,
     &                 xjac,res ,res_norm,neq,twoG,compar,Yield,
     &                 deveps,deveps_kme,treps, Xi,
     &                 phif,xN,istep,xtrnorm, dtime,
     &                 epsv_kme, st,stnorm,xJ1,xJ2tr,
     &                 deps_res,deps_Y,skal,h  ,dY_h  ,
     &               jact  ,deps_h,epspl_kme,
     &               jfile ,ifail ,detff,epsv,temp,tempn,
     &                 dotlam_kme, dotlam, Qcap_kme ,Qcap,xJ1_kme,
     &                 xJ2Inv_kme, xJ3Inv_kme,tau,
     &                 energy, imix, sigvol, xc,
     &                 verbsgp,ndm,lpv,grepsv,ffn,iffn,
     &                 NRotate,  zeta,timef, stAstnorm,
     &                 Theta, xA,epsbar,gg_kme, gg, ggLowerBound_exact,
     &                 Qcapg,fmic2,d_kme,d_iso,
     &                  dotlamd_kme, Qcad_kme, Qcad,dotlamd,dD_res)



cc       if (ltes .gt. 0)
cc   &   write(jfile,fmt='(2x,''Predictor: phif, res_norm'',2e14.5)')
cc   &                     phif,res_norm

cc    stop 'FBKINAD_stre'
      if (ifail .gt. 0)   return
c***************************************
c....Perform nonlinear iteration loop
c***************************************

      do i = 1,neq
        skal(i) = d1
      enddo

      CALL FBKINAD_ITE  (para,npar,sig_k,dtime,nlin,cm,
     &                   nstrn,ifail,skal,val,detff,beta_detff,
     &                   deveps, deveps_kme, treps, Xi,
     &                   epsv_kme,
     &                   st,stnorm,xJ2tr,epspl,Yield,
     &                   ltes,jfile,plas,
     &                   epsv,epspl_kme,
     &                   h,xjac,jact,deps_h,Y_his2,Res,neq,
     &                   Y_min,Y_max,sigv,
     &                   deps_Y,xJ1,xJ2,temp,tempn,
     &                  dotlam_kme, dotlam, Qcap_kme ,Qcap,xJ1_kme,
     &                 xJ2Inv_kme, xJ3Inv_kme, xJ2Inv, xJ3Inv,
     &                 energy, imix, sigvol, xc,
     &                 verbsgp,ndm,lpv,grepsv,ffn,iffn,
     &                 NRotate,  zeta,timef, stAstnorm,
     &                  Theta,xA ,gg_kme, gg,
     &                 fmic2 ,ct21, ct32,  nmicf,d_kme,d_iso,
     &                  dotlamd_kme, Qcad_kme,Qcad,dotlamd)


      do i = 1,neq
         Y_his(i) = Y_his2(i)
      enddo



      if (ifail .gt. 0)    return

cc    sig_k(1) = para(6)
c.. Dieses wieder wegzunehmen ist sehr zeitraubend > 3 h !!!!!!!

      itest = 0
      if (itest .eq. 0) return
          goto 77


cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c+++    return oben wegnehmen, dann wird Y ueberprueft

        sig_k(1) = Y_his(1)  !! dellam

cc      sig_k(1) = h(7)   !!! tf
cc      sig_k(4) = h(1)   !!! Yield
cc      sig_k(1) = para(4)

        do i = 1,nstrn
           jind = (i-1)*neq+1
cc         cm(1,i) = -deps_Y(jind)
           cm(1,i) = -deps_Y(1,i)
cc         cm(2,i) = deps_h(11,i)
        enddo
cc
c xxx
      do iy = 1,1
cccc         iy = 3
      sig_k(iy) = Y_his(iy)
      do j = 1,nstrn
         ind = (j-1)*neq+iy
cc       cm(iy,j) = -deps_Y(ind)
         cm(iy,j) = -deps_Y(iy,j)
      enddo
      enddo

      return
      end


c******************************************************************
      SUBROUTINE FBKINAD_ITE (para,npar,sig_k,dtime,nlin,cm,
     &                       nstrn,ifail,skal,val,detff,beta_detff,
     &                       deveps, deveps_kme, treps, Xi,
     &                       epsv_kme,
     &                       st,stnorm,xJ2tr,epspl,Yield,
     &                       ltes,jfile,plas,
     &                       epsv,epspl_kme,
     &                       h,xjac,jact,deps_h,Y,Res,neq,
     &                       Y_min,Y_max,sigv,
     &                       deps_Y,xJ1,xJ2,temp,tempn,
     &                 dotlam_kme, dotlam, Qcap_kme ,Qcap,xJ1_kme,
     &                 xJ2Inv_kme, xJ3Inv_kme,  xJ2Inv, xJ3Inv,
     &                 energy, imix, sigvol, xc,
     &                 verbsgp,ndm,lpv,grepsv,ffn,iffn,
     &                 NRotate,  zeta,timef, stAstnorm,
     &                 Theta, xA ,gg_kme, gg,
     &                 fmic2 ,ct21, ct32,  nmicf,d_kme,d_iso,
     &                  dotlamd_kme, Qcad_kme,Qcad,dotlamd)

c******************************************************************
c     compute stresses and tangent moduli
c     itype = 1:  linear   hardening
c*******************************************************************
      implicit double precision (a-h,o-z)
      parameter (neqh=2,nparh=37, nstrh = 6)
      double precision FBKINAD_norm,FBKINAD_dot
      dimension  para(*),sig_k(nstrn),cm(nstrn,nstrn),
     &           st(nstrn),deveps(nstrn), deveps_kme(nstrn),
     &           epspl(nstrn),energy(*),
     &           deps_Y(neqh,nstrh+1), epspl_kme(nstrn),
     &           verbsgp(ndm,lpv), grepsv(3), ffn(3,3),xA(nstrn),
     &           Qcap(5), Qcap_kme(5), Qcad_kme(2), Qcad(2)
      dimension  xjac(neq,neq),
     &           res(neq),Y(neq),jact(neq),
     &           Y_max(neq),Y_min(neq),skal(neq),h(30),
     &           val(11),xh(4,4),beta_detff(nstrn)
      dimension  xN(nstrh),
cd 28.7.14   wg Nutzung in Tangente  &           deps_res(neqh*(6+1)),
     &           deps_res(neqh,nstrh+1),
     &           dY_h(11,neqh+1),deps_h(11,6),
     &           Yh(neqh),s(neqh),rjact(neqh),
     &           deps_dfdev(nstrh), deps_dfvol(nstrh),
     &           Ein_ten(nstrh),dD_res(neqh,1), dD_Y(neqh,1),
     &           dT_dd(nstrh), dT_dTdev(nstrh)
      dimension  res_store(neqh,2),y_store(neqh,2), i_store(neqh,2),
     &           resah(neqh), sig_h(6)
      dimension  timef(*), Tdev(nstrh)
      dimension  fmic2(*), ct21(*), ct32(*)  ! Micromorph Hamdoun 21
cd...Tangente:
      dimension DSTNORM_DE(nstrh),
     & DINV_STNORM_DE(nstrh), DINV_STNORM_DE_TDEV(nstrh,nstrh),
     & DN_DE(nstrh,nstrh), DT_DE(nstrh,nstrh), DT_DSTASTNORM(nstrh),
     & AA_TDEV(nstrh), XIDEV_AA_TDEV(nstrh), DSTASTNORM_DE(nstrh),
     & DT_DSTASTNORM_DSTASTNORM_DE(nstrh,nstrh), xIdev_index(3,3,3,3)
      logical    line_done, done,tol_ch
      data d00,d1,d2,d3/ 0.0d0, 1.d0,2.d0,3.d0/

      tol_ch(resr,resa,su,tolr,tols) =
     &     (((resr .lt. tolr   .or. resa .lt. tolr*10000)
     &        .and. resr .lt.  0.98*resa      ) .or.
     &      (resr .lt. tolr*10000 .and. su   .lt. tols) )


c....unknowns y and search direction
      done = .false.
      CALL FBKINAD_PZEROD(s,neq)
      CALL FBKINAD_PZEROD(Yh,neq)
 555  continue

      plas = 1.d0
      CALL  FBKINAD_COP001 (Y,neq,1,Yh)
cc      CALL FBANEV_COP001 (Y,neq,1,s)
cc      CALL FBANEV_PZEROD (Y,neq)

c....Initialize working set
      do i = 1,neq
         jact(i) = 1
      enddo
      nact = neq
      ire  = 0
      nabh = 0
      tolr   = 1.d-10
      tols   = 1.d-10
      maxite = 100
      resa   = 1.d25
      s_norm = 1.d25
c      nlin=10

      if (ltes .gt. 0)
     & write(jfile,fmt='(/,3x,''--- Iteration results ---- '',//,
     &   4x,''ite'','' ilin'',4x,''res'',10x,
     &   ''nact'',2x,''ire '',2x,''nabh'')')

      ite = 0
      done = .false.
      do while ((.not. done) .and. (ite .le.  maxite))
      ite = ite + 1

c...Line Search
      faclin = 1.d0
      ilin  = 0
      line_done  = .false.

c....Projection on admissable region
      do while ((.not. line_done) .and. (ilin .lt.  nlin))
 52      continue
         ifail = 0
         ilin  = ilin + 1
         do i = 1,neq
           Yh(i) = min(max(Y(i) - faclin*s(i),Y_min(i)),Y_max(i))
cc        Yh(i) = Y(i) - faclin*s(i)
         enddo

c...Residual and Jacobian
         lsw = 1
         CALL FBKINAD_RES (para ,npar  ,Yh  ,lsw ,nstrn,
     &                 xjac,res ,res_norm,neq,twoG, compar,Yield,
     &                 deveps,deveps_kme,treps, Xi,
     &                 phif,xN,istep, xtrnorm,dtime,
     &                 epsv_kme, st,stnorm,xJ1,xJ2tr,
     &               deps_res,deps_Y,skal, h     ,dY_h  ,
     &               jact  ,deps_h ,epspl_kme,
     &               jfile  ,ifail,detff,epsv,temp,tempn,
     &                 dotlam_kme, dotlam, Qcap_kme ,Qcap,xJ1_kme,
     &                 xJ2Inv_kme, xJ3Inv_kme,tau,
     &                 energy, imix, sigvol, xc,
     &                 verbsgp,ndm,lpv,grepsv,ffn,iffn,
     &                 NRotate, zeta,timef, stAstnorm,
     &                 Theta, xA,epsbar,gg_kme, gg, ggLowerBound_exact,
     &                 Qcapg,fmic2,d_kme,d_iso,
     &                  dotlamd_kme, Qcad_kme,Qcad,dotlamd,dD_res)

         if (ifail .eq. 98)   then
             faclin = 0.5d0 * faclin
             if (ilin .lt. 10)  goto 52
         endif
         if (ifail .gt. 0)   goto 79

         if (ltes .gt. 1)
     &   write(jfile,fmt='(7x,i3,2x,e12.5)') ilin,res_norm

         if (res_norm .lt. resa .or. res_norm .lt. tolr ) then
              line_done = .true.
         else
              faclin = 0.5d0 * faclin
         endif
      end do

c....Update of unknowns
      CALL  FBKINAD_COP001(yh,neq,1,y)
c..... Write  results
cc         write(jfile,fmt='(/,4x,'' Results '')')
         if (ltes .gt. 3) then
           write(jfile,fmt='(/,4x,'' vector Y '')')
           write(jfile,fmt='(2x,4(1x,e15.6))')
     &                (Y(j),j=1,neq)
           write(jfile,fmt='(4x,'' vector res '')')
           write(jfile,fmt='(2x,4(1x,e15.6))')
     &                (res(j),j=1,neq)
           write(jfile,fmt='(4x,'' working set jact '')')
           write(jfile,fmt='(2x,4(1x,i4))')
     &                (jact(j),j=1,neq)
           write(jfile,fmt='(/,4x,'' Jacobian '')')
           do i = 1,neq
           write(jfile,fmt='(3x,i3,4(1x,e15.6))')
     &            i,(xjac(i,j),j=1,neq)
           end do
         endif

      if (ltes .gt. 0)
     & write(jfile,fmt='(''**'',i3,2x,i3,2x,e12.5,2x,i3,3x,i3,
     &           3x,i3,3x,i3)') ite,ilin,res_norm,nact,ire,nabh

      if (res_norm .lt. 2.d-3)  then
      a=3
      endif
c....Check for convergence
      if (tol_ch(res_norm,resa,s_norm,tolr,tols)) then
              done = .true.
              goto 78
      endif
      resa = res_norm

c....Working set  BERTSEKAS
      do i = 1,neq
         rjact(i) = xjac(i,i)*res(i)
      enddo
      ire = 0
c       CALL FBANEV_ACT (Y ,Y_min,Y_max,jact, rjact, neq, nact,ire)

c...Solve for search direction
      CALL  FBKINAD_GAUSS (xjac  ,res,s ,jact, neq ,1,nabh,nact,s_norm)
      if (ire .gt. 0 .or. nabh .gt. 0)   then
          resa = 0.d0
          do i = 1,neq
             if (jact(i) .gt. 0)  resa = resa + res(i)*res(i)
          enddo
          resa = sqrt(resa)
      endif
      enddo
 78   continue

c....End of Iteration loop
      if (nact .ne. neq)  done = .false.
  79  continue
ccc   if ( h(6) .lt. 0.d0 .or.  .not. done)  then
      if ( .not. done)  then
            if (ifail .eq. 0) ifail = 1
ccc         write(6,*) ifail
            ites = 0
            if (ites .gt. 1)   goto 555
            return
      endif

c*********************************
c...Perform post-iteration steps
c*********************************
cd   27.8.14 Fuer Consistent Tangent implementation
      lsw = 2
         CALL FBKINAD_RES (para ,npar  ,Y   ,lsw ,nstrn,
     &                 xjac,res ,res_norm,neq,twoG, compar,Yield,
     &                 deveps,deveps_kme,treps, Xi,
     &                 phif,xN,istep, xtrnorm,dtime,
     &                 epsv_kme, st,stnorm,xJ1,xJ2tr,
     &               deps_res,deps_Y,skal, h     ,dY_h  ,
     &               jact  ,deps_h ,epspl_kme,
     &               jfile  ,ifail,detff,epsv,temp,tempn,
     &                 dotlam_kme, dotlam, Qcap_kme ,Qcap,xJ1_kme,
     &                 xJ2Inv_kme, xJ3Inv_kme,tau,
     &                 energy, imix, sigvol, xc,
     &                 verbsgp,ndm,lpv,grepsv,ffn,iffn,
     &                 NRotate, zeta,timef, stAstnorm,
     &                 Theta, xA,epsbar,gg_kme, gg, ggLowerBound_exact,
     &                 Qcapg,fmic2,d_kme, d_iso, dotlamd_kme,
     &                 Qcad_kme,Qcad,dotlamd,dD_res)
cd


      delgamma_x = h(1)
      dDelgamma_dStastnorm = h(1)
      xj         = h(2)
      stnorm_tr  = h(3)
      fdev = h(5)
      fvol = h(6)
      Qcadg = h(14)
      fdamage= h(13)
      pot = 5.d0/6.d0
      etadev = h(8)
      etavol = h(9)
      epsipara = h(17)
      fdevs= h(18)


      if (stnorm_tr .le. 0.d0) stnorm_tr = 1.d-12

c....update transformation strain

      delgamma = dtime*dotlam
      do i = 1,nstrn
c        epspl(i) = epspl_kme(i) + delgamma*xN(i)
      epspl(i) = epspl_kme(i) + delgamma*pot*xN(i)*
     &((tau/Qcapg)**(pot-1))*sqrt(3.d0/2.d0)/fdev
      enddo

c      epsv = epsv_kme + delgamma*sqrt(2.d0/3.d0)
      epsv = epsv_kme + delgamma*pot*
     &((tau/Qcapg)**(pot-1))/fdev
      if (epsv .lt. 1.d-15) epsv = 1.d-15

        delgammad = dtime*dotlamd
        d_iso2 = d_kme + delgammad * pot
     &  * ((fdamage/Qcadg)**(pot-1.d0))


c....stresses
      do i = 1,nstrn
       sig_k(i) = fdev*stnorm_tr*xN(i) - twoG*delgamma*xN(i)*
     & pot*((tau/Qcapg)**(pot-1.d0))*sqrt(3.d0/2.d0)
      enddo


      CALL FBKINAD_COP001(sig_k, nstrn, 1, Tdev)
c      signorm  = FBKINAD_norm(sig_k,nstrn)/fdev
      signorm  = FBKINAD_norm(sig_k,nstrn)
      sigv = signorm*sqrt(3.d0/2.d0)


c      sigv= tau

c...Add volumetric part
      if (nstrn .gt. 1)  then

       if (imix .eq. 0)  then
        do j = 1,3
             sig_k(j) = sig_k(j) + fvol*xJ1/3.d0
        enddo
       else
             sigvol = fvol*xJ1/3.d0
             do i = 1,3
                sig_k(i) = sig_k(i)
             enddo
       endif
      endif

c---------------------------------
c....Tangent stiffnes matrix
c---------------------------------
cd   27.8.14 Fuer Consistent Tangent implementation
cd      do j = 1,nstrn      !siehe auch fbkina_res!!!!!!!
cd        deps_res(1,j)= twoG * xN(j)
cd      enddo
c...Solve linear equation for deps_Y
      CALL FBKINAD_GAUSS (xjac,deps_res,deps_Y,jact,neq,nstrn+1,
     &                   nabh,nact,s_norm)

c... derivite of damage degradatrion function with respect of Eps
      CALL FBKINAD_PZEROD (deps_dfdev,nstrn)
      CALL FBKINAD_PZEROD (deps_dfvol,nstrn)
c............................................................
      DO i= 1, nstrn
      deps_dfdev(i)= -etadev*(-deps_Y(2,i))*fdevs/(1.d0+epsipara)
      deps_dfvol(i)= -etavol*(-deps_Y(2,i))*fvol
      ENDDO

cc consistent tengt C1

      CALL FBKINAD_PZEROD (cm,nstrn*nstrn)
       do i = 1,nstrn
      do j = 1,nstrn
cd
      cm(i,j) = twoG*twoG*delgamma/stnorm_tr * xN(i) * xN(j)*
     &   pot*((tau/Qcapg)**(pot-1.d0))*sqrt(3.d0/2.d0)
     &   + twoG*pot*sqrt(3.d0/2.d0)*xN(i)*deps_Y(1,j) *
     & ( ((tau/Qcapg)**(pot-1.d0))*delgamma_x + sqrt(3.d0/2.d0)*
     &  ((pot-1.d0)/Qcapg) *delgamma*((tau/Qcapg)**(pot-2.d0)) )
     & + stnorm_tr * xN(i)*deps_dfdev(j)
      enddo
      enddo
      do i = 1,nstrn
      do j = 1,nstrn
      if ( dabs(cm(i,j)) .lt. 1.d-16 ) then
        cm(i,j) = 0.d0
      end if
      enddo
      enddo

      sfact = twoG*(fdev - delgamma*twoG/(stnorm_tr)*
     &  pot*((tau/Qcapg)**(pot-1))*sqrt(3.d0/2.d0) )
      do i=1,3
            cm(i,i) =  cm(i,i) + sfact
      enddo
      do i = 4 ,nstrn
            cm(i,i) =  cm(i,i) + sfact/d2
      enddo
      do i=1,3
      do j=1,3
            cm(i,j) = cm(i,j) - sfact/d3
      enddo
      enddo
cd      ....Add volumetric part to tangent moduli
      CALL FBKINAD_PZEROD (Ein_ten,nstrn)
      Ein_ten(1)=1
      Ein_ten(2)=1
      Ein_ten(3)=1

      if (imix .eq. 0)  then
        do i=1,3
        do j = 1,3
            cm(i,j) = cm(i,j) + fvol*compar
     & + fvol*xJ1/3.d0 *Ein_ten(i) * deps_dfvol(j)
        enddo
        enddo
      endif
c-------------------------------
c...damage tangent moduli
c-------------------------------
c.
             thta     = fmic2(2)
             hardmic  = fmic2(3)
             hardmic2 = fmic2(4)
             fmic2(1) = d_iso
c----------------------------------------------------
c        Tagent ct21
c----------------------------------------------------
c...Solve linear equation for dD_Y derivitive of Y unkown vector with respect to
      CALL FBKINAD_GAUSS (xjac,dD_res,dD_Y,jact,neq,1,
     &                   nabh,nact,s_norm)

cccc
            dfdev1 = h(15)
            dfvol1=h(16)


        CALL FBKINAD_PZEROD(dT_dd,6)
        CALL FBKINAD_PZEROD(dT_dTdev,6)

ccccccc derivitve of T with respect to d_iso
cccccc derivitive of deviatoric part
        DO i=1,nstrn
        dT_dd(i)= dfdev1*stnorm_tr*xN(i) - twoG*delgamma*xN(i)*
     & pot*((tau/Qcapg)**(pot-1.d0))*sqrt(3.d0/2.d0)
        ENDDO
cccc    Add volumetric part
        DO i=1,3
            dT_dd(i)= dT_dd(i)+  dfvol1*xJ1/3.d0
        ENDDO
ccccccc derivitve of T with respect to ||Tdeveff||
        Do i=1,nstrn
        dT_dTdev(i)= -twoG*pot*xN(i)*sqrt(3.d0/2.d0)*
     & ( delgamma_x*((tau/Qcapg)**(pot-1.d0)) +
     &  (delgamma*(pot-1.d0)/Qcapg)*sqrt(3.d0/2.d0)*
     &   (tau/Qcapg)**(pot-2.d0) )
        ENDDO
ccccccc
        do i = 1,nstrn   !Hamdoun
        ct21(i) = dT_dd(i)*(-dD_Y(2,1))+
     &  dT_dTdev(i) *(-dD_Y(1,1))
        enddo ! Hamdoun

c----------------------------------------------------
c
        DO i = 1,nstrn   !
        ct32(i) = -hardmic* (-deps_Y(2,i))
        enddo
c----------------------------------------------------

c         CALL PZEROD(ct32,nmicf*nstrn)


c-------------------------------
c        Tagent ct41 fmic2(5)
c----------------------------------------------------

          fmic2(5)= hardmic*(1.d0 + dD_Y(2,1))


c...compute epspl
      do j = 1,nstrn
         epspl(j) = epspl(j)
         if (j.le. 3) epspl(j) = epspl(j)
      enddo

c...Invariants
      CALL FBKINAD_INV (sig_k, nstrn,  xJ2Inv,  xJ3Inv)

      return
      end






c********************************************************************
      SUBROUTINE FBKINAD_ACT (Y  ,Y_min,Y_max,jact ,res, neq, nact,ire)
c********************************************************************
c***  Determination of working set
c********************************************************************
      implicit double precision (a-h,o-z)
      dimension Y(neq), Y_min(neq),Y_max(neq), jact(neq), res(neq)
      nact = 0
      ire = 0
      eps = 1.e-10
      do 100 i = 1,neq
      if ((Y(i) .eq. Y_min(i) .and. res(i) .gt. eps )  .or.
     &    (Y(i) .eq. Y_max(i) .and. res(i) .lt. eps ))   then
          if (jact(i) .gt. 0) then
               ire = ire + 1
               jact(i) = -abs(jact(i))
          endif
      else
          if (jact(i) .le. 0) then
              ire = ire + 1
              jact(i) = abs(jact(i))
          else
              jact(i) = 1
          endif
          if (jact(i) .ne. 0)  nact = nact + 1
      endif
 100  continue
      return
      end
cd  7.11.13   a=Jacobian, c=Residuum, x=Jacobian⁻1*Residuum???
c********************************************************************
      SUBROUTINE FBKINAD_GAUSS (a,c,x,jact,nres,nrs,nabh,nact,s_norm)
c********************************************************************
c      Funktion : Gauss-Gleichungsloeser fuer singulaere Matritzen A
c                 Funktioniert auch fuer neg. definite A->Zeilentausch
c                 nrs = number of rhs
c********************************************************************
      implicit double precision (a-h,o-z)
      parameter (nresh = 8)
      dimension a(nres,nres), c(nres,nrs), x(nres,nrs), jact(nres)
      dimension ip(nresh),is(nresh),ah(nresh,nresh),
     &          del_res(nresh)


      if (nrs .eq. 1) then
          do i = 1,nres
          do j = 1,nres
             if (jact(i) .gt. 0 .and. jact(j) .gt. 0) ah(i,j) = a(i,j)
          enddo
          enddo
ccccccc   CALL FBKINAD_COP001(a,nres,nres,ah)
ccccccc   CALL FBKINAD_COP001(c,nres,1,ch)
      endif

      eps=1.d-14

c...max. diagonal element
      gam = -1.d30
      do  i = 1,nres
      if (jact(i) .gt. 0)  gam = max (gam, abs(a(i,i)))
      end do
      eps = gam*eps

      CALL FBKINAD_PZEROD (x,nres*nrs)
      do 31 i=1,nres
         ip(i) = i
         is(i) = i
c...Note: is(i) is not used here
 31   continue

      nabh = 0

c********************************************************
c.....Factorization................................
c********************************************************

c....Unabhaengige Zeilen
      nun = 0
C....maximales Zeilenelement
C....maximales Spaltenelement
      mS  = 0
C
      do 30 k=1, nres
        kh  = is(k)
        if (jact(kh) .gt. 0) then
C...Pivoting
           pivo = 0.0d0
           mrow = 0
           diag = a(ip(k),kh)
           do 38 i = k,nres
            if (jact(ip(i)) .gt. 0) then
                if (abs(a(ip(i),kh)) .gt. pivo) then
                   pivo = abs(a(ip(i),kh))
                   mrow = i
                endif
            endif
 38         continue
           if (pivo .gt. eps)  then
             nun = nun + 1
             mS  = k
           else
             jact(k) = 0
             nabh = nabh + 1
             goto 30
           endif
             if (abs(diag) .le. eps)  then
             ldum     = ip(mrow)
             ip(mrow) = ip(k)
             ip(k)    = ldum
           endif

           do 50 i=k+1, nres
               if (jact(ip(i)) .gt. 0) then
                  r=a(ip(i),kh) / a(ip(k),kh)
                  do irs = 1,nrs
                  c(ip(i),irs)=c(ip(i),irs)-r*c(ip(k),irs)
                  enddo
                  do 60 j=k, nres
                    if (jact(is(j)).gt.0)  then
                        a(ip(i),is(j)) = a(ip(i),is(j)) -
     &                                   r*a(ip(k),is(j))
                    endif
  60              continue
               endif
  50       continue
        endif

c...nresh unabhaengige Zeilen gefunden
      if (nun .eq. nresh)   goto 35
 30   continue
 35   continue

c...delete dependent rows (not necessary here ?!)

      do 70 j = k+1,nres
         if (jact(is(j)) .gt. 0)  then
             jact(is(j)) = 0
             nabh = nabh + 1
         endif
  70  continue
cc      nact = nact - nabh

c.....Backsubstitution

      do 92 irs = 1,nrs
      do 90 k=mS,1,-1
      if (jact(is(k)).gt.0) then
         sum = 0.d0
         do 91 j=k+1,mS
            if (jact(is(j)) .gt. 0) then
                sum = sum + a(ip(k),is(j))*x(is(j),irs)
            endif
 91      continue
         x(is(k),irs)=(c(ip(k),irs) - sum)/a(ip(k),is(k))
      endif
 90   continue
 92   continue

c...Check for increasing

      if (nrs .eq. 1)   then
       s_norm = 0.d0
       do i = 1,nres
          if (jact(i) .gt. 0)  then
              s_norm = s_norm + x(i,1)*x(i,1)
              del_res(i) = 0.d0
              do j = 1,nres
              if (jact(j).gt.0) del_res(i)=del_res(i)+ah(i,j)*x(j,1)
              enddo
          else if (jact(i) .eq. 0)  then
              jact(i) = 1
          endif
       enddo
       s_norm = sqrt(s_norm)
      endif
      return
      end


c*******************************************************************
      SUBROUTINE FBKINAD_JAC (para,npar,sig_k,dtime,cm,
     &                  his1,nhis,eps,epsn,
     &                  nstrn,ifail,plas,Yield,
     &                  Y_his,nlin,ltes,jfile,val,detff,beta_detff,
     &                  deveps,deveps_kme, treps, Xi,
     &                  epsv_kme,epspl,sigv,
     &                  deps_Y,epspl_kme,
     &                  epsv,xJ1,xJ2,temp,tempn,
     &                 dotlam_kme, dotlam, Qcap_kme,Qcap,xJ1_kme,
     &                 xJ2Inv_kme, xJ3Inv_kme, xJ2Inv, xJ3Inv,
     &                 energy, imix, sigvol, xc,
     &                 verbsgp,ndm,lpv,grepsv,ffn,iffn,
     &                    NRotate, zeta,timef,
     &                   Theta,xA,gg_kme, gg,
     &                  ggLowerBound_exact, Qcapg)
c********************************************************************
c     compute stresses and tangent moduli
c     itype = 1:  linear and kinematic  hardening
c********************************************************************
      implicit double precision (a-h,o-z)
      double precision FBKINAD_norm,FBKINAD_dot
      parameter (neq=2, nparh=37,nstrh = 6)
      dimension  para(*),sig_k(nstrn),cm(nstrn,nstrn),
     &           deveps(nstrn), deveps_kme(nstrn),
     &           Y_his(neq),yh(neq),
     &           epspl(nstrn),beta_detff(nstrh),
     &           deps_Y(neq,nstrn+1),epspl_kme(nstrn),
     &           val(11),energy(*),verbsgp(ndm,lpv), grepsv(3),ffn(3,3),
     &           Qcap(5), Qcap_kme(5)
      dimension  st(nstrh), his1(nhis),eps(nstrn),xN(nstrh),
     &           epsn(nstrn),xA(nstrh), epsn_1(nstrh)
      dimension  xjac(neq,neq),res(neq),y(neq),skal(neq),
     &           jact(neq),deps_res(neq,nstrh+1),
     &           h(30),dY_h(11,neq+1),deps_h(11,6)
      dimension  resh(neq),xjach(neq,6),epsh(6),kpar(nparh)
      dimension  timef(2)

c...Initialization:
      hstep = 1.d-10
      hstep_min = 1.d-7
      hstep_mul = 1.d-5
      detff = 1.1d0

c....unknowns y and search direction
      Y(1) = 0.2219d+0

      Y(1) =  1.79228d0

c...Initialization:

      iin = 1
      open(iin,file='uma.stp',status='unknown')
      read(iin,*) isteu,kincr
      read(iin,*) inum,hstep_min,hstep_mul
      read(iin,*) (Y(i),i=1,neq)
      close(iin)

      if(hstep_min.gt.0.1d-2)stop'*** hard_jac:hstep_min too large'
      if(hstep_mul.gt.0.1d-2)stop'*** hard_jac:hstep_mul too large'


      do i = 1,neq
         skal(i) = 1.d0
         jact(i) = 1
      enddo
      istep = 1

      lsw = 0
      CALL FBKINAD_RES (para  ,npar  ,Y   ,lsw ,nstrn,
     &                 xjac,res ,res_norm,neq,twoG, compar,Yield,
     &                 deveps,deveps_kme,treps, Xi,
     &                 phif,xN,istep,xtrnorm,dtime,
     &                 epsv_kme, st,stnorm,xJ1,xJ2tr,
     &                 deps_res,deps_Y,skal,h     ,dY_h  ,
     &               jact  ,deps_h , epspl_kme,
     &               jfile  ,ifail,detff,epsv,temp,tempn,
     &                 dotlam_kme, dotlam, Qcap_kme ,Qcap,xJ1_kme,
     &                 xJ2Inv_kme, xJ3Inv_kme,tau,
     &                 energy, imix, sigvol, xc,
     &                 verbsgp,ndm,lpv,grepsv,ffn,iffn,
     &                 NRotate, zeta,timef, stAstnorm,
     &                 Theta, xA,epsbar,gg_kme, gg, ggLowerBound_exact,
     &                 Qcapg,fmic2,d_kme, d_iso, dotlamd_kme,
     &                 Qcad_kme,Qcad,dotlamd,dD_res)




      do i = 1,neq
         jact(i) = 1
      enddo

      if (isteu .eq. 1) then
            nanz = neq
      else if (isteu .eq. 2) then
            nanz = nstrn
      else
         stop '**** FBKINAD_jac: isteu is wrong '
      endif

c...loop over unknowns

      do 100 ieq = 0,nanz
        CALL FBKINAD_COP001(Y,neq,1,Yh)

        CALL FBKINAD_COP001(eps,nstrn,1,epsh)

c...Prepare for numerical differentiation

        if (ieq .gt. 0)  then
            if (isteu .eq. 1) then
                hstep = abs(Y(ieq))*hstep_mul
                hstep = max(hstep_min,hstep)
                Yh(ieq) = Yh(ieq) + hstep
            else  if (isteu .eq. 2) then
                hstep = abs(eps(ieq))*hstep_mul
                hstep = max(hstep_min,hstep)
                epsh(ieq) = eps(ieq) + hstep
            endif
        endif

      CALL FBKINAD_HIS1 (epsh,epsn,his1,nhis,nstrn,neq,
     &             deveps,deveps_kme, treps,
     &             epsv_kme,Y_his,plas,epspl_kme, epspl, epsv,
     &             Qcap_kme,dotlam_kme,xJ1_kme,
     &             xJ2Inv_kme, xJ3Inv_kme,timef, para,
     &             NRotate, epsn_1, xA,gg_kme,d_kme,
     &             dotlamd_kme, Qcad_kme)

c.... Anisotropy angle
       CALL FBKINAD_ANGLE (nstrn, epspl_kme ,epsn,zeta,epsn_1)

c...Gradient and Jacobian

        lsw = -2
        if (ieq .gt. 0) lsw = -1
      CALL FBKINAD_RES (para  ,npar  ,Yh   ,lsw ,nstrn,
     &                 xjac,res ,res_norm,neq,twoG, compar,Yield,
     &                 deveps,deveps_kme,treps, Xi,
     &                 phif,xN,istep,xtrnorm,dtime,
     &                 epsv_kme,st,stnorm,xJ1,xJ2tr,
     &               deps_res,deps_Y,skal,h     ,dY_h  ,
     &               jact  ,deps_h ,epspl_kme,
     &               jfile  ,ifail,detff,epsv,temp,tempn,
     &                 dotlam_kme, dotlam, Qcap_kme ,Qcap,xJ1_kme,
     &                 xJ2Inv_kme, xJ3Inv_kme,tau,
     &                 energy, imix, sigvol, xc,
     &                 verbsgp,ndm,lpv,grepsv,ffn,iffn,
     &                 NRotate,  zeta,timef, stAstnorm,
     &                 Theta, xA,epsbar,gg_kme, gg, ggLowerBound_exact,
     &                 Qcapg,fmic2,d_kme, d_iso, dotlamd_kme,
     &                 Qcad_kme,Qcad,dotlamd,dD_res)



        if (ieq .eq. 0)  then
           CALL FBKINAD_COP001(res,neq,1,resh)
        else
           do j = 1,neq
           xjach(j,ieq) = (res(j)-resh(j))/hstep
           enddo
        endif

 100  continue

c..... Write residual vector and jacobian

          write(jfile,fmt='(/,1x,'' Jacobian analytical '')')

          if (isteu .eq. 1) then
            do i = 1,neq
            write(jfile,fmt='(1x,i1,4(1x,e18.9))')
     &           i,(xjac(i,j),j=1,neq)
            end do
          else if (isteu .eq. 2) then
            do i = 1,neq
            write(jfile,fmt='(1x,i1,4(1x,e18.9))')
     &             i,(deps_res(i,j),j=1,nstrn+1)
            end do
          endif


          write(jfile,fmt='(/,2x,'' Jacobian numerically'')')
          do i = 1,neq
          write(jfile,fmt='(1x,i1,4(1x,e18.9))')
     &             i,(xjach(i,j),j=1,nanz)
          end do
ccccc return

      close(1)
      close(2)
      close(3)
      close(4)
      stop '***** stop in FBKINAD_jac '
      end

c******************************************************************
C>
C>    Geschichtsvariablen auslesen.
C>    Trialsstrains berechnen.
C>
C>    @param[in] his1 Feld fuer Geschichtsvariablen wie inelast.
C>    Dehnungen und Anisotropietensor aus vorVersuch, etc.
C>    @param[in] nstrn Dimension der Dehnungen, Anisotropietensor, etc.
C>    @param[in] angle Probenentnahmewinkel aus Datei: daten
C>    @param[out] xA Anisotropietensor 2ter Stufe
C>    @param[out] NRotate Indikator ob vor- (0) oder nach- (1) Versuch
C>    @param[out] epspl_kme Initiale inelastische Dehnungen aus
C>   vorausgegangenem Inkrement, werden hier ausgelesen
c***********************************************************************
      SUBROUTINE FBKINAD_HIS1 (eps,epsn,his1,nhis,nstrn,neq,
     &                  deveps,deveps_kme, treps,
     &                  epsv_kme,Y_his,plas,epspl_kme, epspl, epsv,
     &                  Qcap_kme, dotlam_kme,xJ1_kme,
     &                  xJ2Inv_kme, xJ3Inv_kme,timef, para,
     &                  NRotate, epsn_1, xA,gg_kme,d_kme,
     &                  dotlamd_kme, Qcad_kme)
c********************************************************************
c....extract history variables and compute trial strains
c********************************************************************
      implicit double precision (a-h,o-z)
      common /paraxuma/ iexv, angle, i1, i2, i3, r1, r2, r3
      parameter (nstrh = 6, nparh=37)
      double precision FBKINAD_norm,FBKINAD_dot
      dimension eps(nstrn),epsn(nstrn),
     &          deveps(nstrn),deveps_kme(nstrn),timef(2),
     &          epspl_kme(nstrn), his1(nhis),Y_his(neq),epspl(nstrn),
     &          para(nparh), wfaci(3),
     &          epsn_1(nstrn), xA(nstrn), Qcap_kme(5), Qcad_kme(2)
      pi=dasin(1.d0)*2.d0


c....deviatoric trial strains
      do i = 1,nstrn
           epspl_kme(i) = his1(i)
c           xA(i)        = his1(nstrn+i)
           epsn_1(i)    = his1(2*nstrn+i)
      enddo


cd...Initialize data from pre-test (fuer para)...Zulaessig!
      if (timef(2) .eq. 0.d0)  then
        do i=1, nstrn
           epspl_kme(i) =0.0
        enddo
      endif

      epsv_kme     = his1(3*nstrn+1)
      dotlam_kme   = his1(3*nstrn+2)
      xJ1_kme      = his1(3*nstrn+3)
      xJ2Inv_kme   = his1(3*nstrn+4)
      xJ3Inv_kme   = his1(3*nstrn+5)
      NRotate      = his1(3*nstrn+6)

      Qcap_kme(1)  = his1(3*nstrn+7)
      Qcap_kme(2)  = his1(3*nstrn+8)
      Qcap_kme(3)  = his1(3*nstrn+9)

cd   springendes g beim Beginn des NV glaetten
      gg_kme = his1(3*nstrn+10)

cd  damage variable
      d_kme  = his1(3*nstrn+11)
      dotlamd_kme = his1(3*nstrn+12)
      Qcad_kme(1) = his1(3*nstrn+13)
      Qcad_kme(2) = his1(3*nstrn+14)
cd Yhis
      Y_his(1) = his1(3*nstrn+12)
      Y_his(2) = his1(3*nstrn+15)
cd...Fuer PARA: time wird zu Beginn des NRotateuchs auf 0 gesetzt.
cd...Fuer UMA:  time wird fuer neue Lastfaelle (VV-NV) nicht auf 0 gesetzt!
cd...para(40) gibt an, wann der NV beginnt, hier aufpassen beim aufruf
cd...durch vwpara

      time_rotate  = para(27)-1.d-8
      if (NRotate .eq. 0 .and. timef(2) .ge. time_rotate ) then
           NRotate = 1
         angle = para(28) !fuer uma + ina aktivieren, bei mehreren paraNV deakt
             end if



      if (nstrn .eq. 1) then
          deveps(1)  = eps(1)
      else
          treps     = eps(1) + eps(2) + eps(3)

c....deviatoric elastic trial strains
          deveps(1) = eps(1)-treps/3.d0
          deveps(2) = eps(2)-treps/3.d0
          deveps(3) = eps(3)-treps/3.d0

          do i = 4,nstrn
             deveps(i) = eps(i)
          enddo
      endif

      return
      end

c******************************************************************
C>
C>    Geschichtsvariablen in his2 speichern.
C>
C>    @param[out] his2 Feld fuer Geschcihtsvariablen wie inelast.
C>    Dehnungen und Anisotropietensor aus vorVersuch, etc.
C>    @param[in] nstrn Dimension der Dehnungen, Anisotropietensor, etc.
C>    @param[in] angle Probenentnahmewinkel aus Datei: daten
C>    @param[out] NRotate Indikator ob vor- oder nach- Versuch,
C>                   funktioniert bisher nur fuer genau einen vorVersuch
C>    @param[in] epspl_kme Initiale inelastische Dehnungen aus
C>   vorausgegangenem Inkrement, werden hier ausgelesen
c***********************************************************************
      SUBROUTINE FBKINAD_HIS2 (ksw,his1,his2,nhis,nstrn,neq,
     &                  epspl,Y_his,plas,
     &                  epsv,xJ1,xJ2 ,Xi,Qcap, dotlam,
     &                  xJ2Inv, xJ3Inv,trepspl, para, NRotate,
     &                  epsn, epsn_1,  epsv_kme,xA,gg,d_iso,
     &                  Qcad,dotlamd)
c********************************************************************
c....insert results into history arrray
c********************************************************************
      implicit double precision (a-h,o-z)
      parameter (nparh=37, nstrh=6)
      dimension his1(nhis),his2(nhis),epspl(nstrn),Y_his(neq),
     &          para(nparh), epsn(nstrn), epsn_1(nstrn),
     &          xA(nstrn), Qcap(5), Qcad(2)

      do i = 1,nstrn
         his2(i)         = epspl(i)
c         his2(nstrn+i)   = xA(i)
         his2(2*nstrn+i) = epsn(i)
      enddo

      his2(3*nstrn+1) = epsv
      his2(3*nstrn+2) = dotlam
      his2(3*nstrn+3) = xJ1
      his2(3*nstrn+4) = xJ2Inv
      his2(3*nstrn+5) = xJ3Inv
      his2(3*nstrn+6) = NRotate
      his2(3*nstrn+7) = Qcap(1)
      his2(3*nstrn+8) = Qcap(2)
      his2(3*nstrn+9) = Qcap(3)

cd   springendes g beim Beginn des NV glaetten
      his2(3*nstrn+10) = gg
cd  damage variable
      his2(3*nstrn+11) = d_iso
      his2(3*nstrn+12) = dotlamd
      his2(3*nstrn+13) = Qcad(1)
      his2(3*nstrn+14) = Qcad(2)
      his2(3*nstrn+15) = Y_his(2)

c     Y_his(2) = his1(3*nstrn+15)
c      d_kme  = his1(3*nstrn+11)
c      dotlamd_kme = his1(3*nstrn+12)
c      Qcad_kme(1) = his1(3*nstrn+13)
c      Qcad_kme(2) = his1(3*nstrn+14)

      trepspl = epspl(1) + epspl(2) + epspl(3)

      if (ksw .gt. 0)   return

c...Only for direct problem

      do i = 1,neq
cc       his1(nstrn+2+i) =  Y_his(i)
      enddo

      return
      end

c********************************************************************
      SUBROUTINE FBKINAD_IN (nr,imate,para,npar,nhis,incr,nhis3,
     &                     iptyp,isym,nq)
c********************************************************************
c     read input data and prepare for feap-routine
c********************************************************************
      implicit double precision (a-h,o-z)
      common /paraxuma/ iexv, angle
      parameter (nparh=37)
      common /kiofile/ ifile,jfile
      dimension para(*)
      if (nr .eq. 1)  then
        npar = nparh
        read (ifile,*) (para(i),i=1,npar)
        emod = para(2)
        xxue = para(3)
        itype = int(para(1))
        if (itype .gt. 10) itype = itype-(itype/10)*10
        if (itype .gt. 0) then
         write(jfile,1300) (para(i),i=2,16)
 1300    format(5x,'FBKINAD: material data for',/
     &   7x,'Mode: linear hardening.................',/,
     &   7x,'Youngs-modulus.........................d02..',g12.5,/,
     &   7x,'Poissons-ratio.........................d03..',g12.5,/,
     &   7x,'dotgam1................................d04..',g12.5,/,
     &   7x,'dotgamd1...............................d05..',g12.5,/,
     &   7x,'dotgamd2...............................d06..',g12.5,/,
     &   7x,'Afactp.................................d07..',g12.5,/,
     &   7x,'Afactd1................................d08..',g12.5,/,
     &   7x,'Afactd2................................d09..',g12.5,/,
     &   7x,'H1.....................................d10..',g12.5,/,
     &   7x,'H2.....................................d11..',g12.5,/,
     &   7x,'Qstar1.................................d12..',g12.5,/,
     &   7x,'Qcap01.................................d13..',g12.5,/,
     &   7x,'Hardd1.................................d14..',g12.5,/,
     &   7x,'Hardd2.................................d15..',g12.5,/,
     &   7x,'Qstard.................................d16..',g12.5)
         write(jfile,1301) (para(i),i=17,24)
 1301    format(5x,'FBKINAD: material data for',/
     &   7x,'Line search parameter..................d17..',g12.5,/,
     &   7x,'LS/TEST 1: TEST, 2: LS, 3: LS/TEST.....d18..',g12.5,/,
     &   7x,'etadev1................................d19..',g12.5,/,
     &   7x,'etavol1................................d20..',g12.5,/,
     &   7x,'etadev2................................d21..',g12.5,/,
     &   7x,'etavol2................................d22..',g12.5,/,
     &   7x,'fdamage01..............................d25..',g12.5,/,
     &   7x,'fdamage02 .............................d26..',g12.5)


c...Initilize paraxum
         iexv = -1
         angle = 0.d0

cc      else if (itype .eq. 2 .or. itype .eq. 3)   then
cc       stop '**** FBKINAD_in: itype ist falsch'
cc       if (itype .eq. 2)  para(5) = 0.d0
cc
       else
         write(jfile,fmt='(''**** FBKINAD: itype = '',i4,
     &                     '' wrong'')') itype
         stop'**** FBKINAD_in: itype is wrong'
       endif
      endif

      incr = 1
      isym = 1
      if (iptyp .eq. 1)  then
          nhis = 1 + 1  + 2 + 1 + 1
      else if (iptyp .lt. 4)  then    !ATen + NV + epsn_1
          nhis = 4+1  + 2 + 1 + 1 + 2 + 6 + 1 + 4 +1 + 6
          nhis = 3*4  + 9
      else
          nhis = 6+1  + 2 + 1 + 1 + 2 + 6 + 1 + 4 +1 + 6
          nhis = 3*6  + 9 + 1 + 1 + 3+2
      endif
      nhis3 = nhis
c...Only for FBlog
      nq  = 2
      return
      end

c********************************************************************
      SUBROUTINE FBKINAD_PP (npvpf5,tpvpf,iptyp)
c********************************************************************
c     prepare for plot variables
c********************************************************************
      implicit double precision (a-h,o-z)
      character*10 tpvpf(*)
c....Prepare for plot variables

c...stresses
      if (iptyp .eq. 1)   then
        tpvpf(1) = 'S11       '
      else if (iptyp .eq. 3)   then
        tpvpf(1) = 'SRR       '
        tpvpf(2) = 'SZZ       '
        tpvpf(3) = 'SRZ       '
        tpvpf(4) = 'STT       '
      else if (iptyp .eq. 4)   then
        tpvpf(1) = 'SXX       '
        tpvpf(2) = 'SYY       '
        tpvpf(3) = 'SZZ       '
        tpvpf(4) = 'SXY       '
        tpvpf(5) = 'SYZ       '
        tpvpf(6) = 'SXZ       '
      else
        tpvpf(1) = 'SXX       '
        tpvpf(2) = 'SYY       '
        tpvpf(3) = 'SZZ       '
        tpvpf(4) = 'SXY       '
      endif

c....other variables
      if (iptyp .eq. 1)   then
        tpvpf(2) = 'EPSV      '
        tpvpf(3) = 'SIGV      '
        tpvpf(4) = 'YIELD     '
        tpvpf(5) = 'XJ1       '
        tpvpf(6) = 'epsx      '
        npvpf5   = 6
      else if (iptyp .lt. 4)   then
        tpvpf(5)  = 'EPSV      '
        tpvpf(6)  = 'SIGV      '
        tpvpf(7)  = 'HARD      '
        tpvpf(8)  = 'xJ1       '  !!        'YIELD     '
        tpvpf(9)  = 'EPSX     '
        tpvpf(10) = 'EPSX      '
        tpvpf(11) = 'GAMMA     '
        tpvpf(12) = 'TREPSP    '
        tpvpf(13) = 'GREP1    '
        tpvpf(14) = 'GREP2    '
        tpvpf(15) = 'ALPH     '
        npvpf5   = 21
      else
        tpvpf(7)  = 'EPSV      '
        tpvpf(8)  = 'SIGV      '
        tpvpf(9)  = 'HARD      '
        tpvpf(10) = 'SOFT       ' !! 'YIELD     '
        tpvpf(11) = 'QGES      '
        tpvpf(12) = 'LINHARD    '
cc      tpvpf(12) = 'EPSVV     '
        tpvpf(13) = 'EPSX    '!'gg_exact     '
        tpvpf(14) = 'gg_    '
        tpvpf(15) = 'ZETA      '
        tpvpf(16) = 'EX      '
        tpvpf(17) = 'D    '
        npvpf5   = 17
      endif
      return
      end
c********************************************************************
      SUBROUTINE FBKINAD_IP (plotv,nplotv,sig,sigv,Yield,nstr,xJ1,xJ2,
     &                     epsv,epsx,gamma,Qcap,trepspl,grepsv,
     &                     zeta, Theta, para,  ggLowerBound_exact,
     &                     Qcapg,eps,d_iso)
c********************************************************************
c     insert plot variables
c********************************************************************
      implicit double precision (a-h,o-z)
      dimension sig(nstr),plotv(nplotv),grepsv(3), Qcap(5), para(31)
      dimension eps(nstr)
      pi=dasin(1.d0)*2.d0
      do 70 i = 1,nstr
 70   plotv(i) = sig(i)
      plotv(nstr+1) = epsv
      plotv(nstr+2) = sigv
      plotv(nstr+3) = Qcap(3)
      plotv(nstr+4) = Qcap(1)
      plotv(nstr+5) = Qcapg
      plotv(nstr+6) = Qcap(2)
      plotv(nstr+7) = epsx !ggLowerBound_exact !exact calucaltion
      plotv(nstr+8) = ( (-1*Qcap(1)**2/para(13))  )!limiting case
     &              / ( Qcap(1) + Qcap(2) ) +1.d0 !Qstar(1)=para(13)
      plotv(nstr+9) = zeta
      plotv(nstr+10) = eps(1)
      plotv(nstr+11) = d_iso
cd      plotv(nstr+15) = Theta*180.d0/pi !loading direction
cd      plotv(nstr+15) = epsv
      int = nstr+11
      if ((int + 1) .le. 10)  then
          plotv(nstr+6) = epsx
          plotv(nstr+7) = gamma
      endif

      return
      end

c********************************************************************
      SUBROUTINE FBKINAD_JAC2 (para,npar,his1,his2,nhis,nhis3,kpar,
     &                       npar_act,
     &              eps,epsn,plotv,nplotv,sig_k,cm,ifail,nstrn,dtime,
     &                jfile ,incr,iptyp,imate, isym,temp,tempn,
     &                energy, imix, sigvol, xc,timef,
     &                verbsgp,ndm,lpv, ffn, iffn)
c********************************************************************
c....compute partial derivative of r w.r.t.
c     eps,y,para
c********************************************************************
      implicit double precision (a-h,o-z)
      common /paraxuma/ iexv, angle
      parameter (nstrh=6,no_max=20, neq=2, nparh=37)
      dimension eps(nstrn),epsn(nstrn),his1(nhis),his2(nhis),
     &          para(*),cm(nstrn,nstrn),plotv(nplotv),
     &          sig_k(nstrn),kpar(npar_act),
     &          energy(*), verbsgp(ndm,lpv),
     &          grepsv(3), ffn(3,3), timef(2), Qcap(5), Qcap_kme(5)
      dimension  xjac(neq,neq),res(neq),y(neq),
     &           jact(neq),deps_res(neq*(6+1)),
     &           h(30),dY_h(11,neq+1),deps_h(11,6),
     &           skal(neq)
      dimension  deveps(nstrh),deveps_kme(nstrh),
     &           Y_his(neq),epspl_kme(nstrh),epspl(nstrh),
     &           epsn_1(nstrh),      st(nstrh),
     &           deps_Y(neq*(nstrh+1)),xN(nstrh)
      dimension  resh(neq),dres_ana(neq*no_max),epsh(6),Yh(neq),
     &           dres_num(neq*no_max),parah(nparh), xA(nstrh),
     &           his1h(30)
      ind(i,j,n) = n*(j-1) + i

c...Initialization:

      iin = 1
      open(iin,file='uma.stp',status='unknown')
      read(iin,*) isteu,kincr
      read(iin,*) inum,hstep_min,hstep_mul
      read(iin,*) (y(i),i=1,neq)
      close(iin)

      if(hstep_min.gt.0.1d-2)stop'**** FBKINAD_jac2:hstep_min too large'
      if(hstep_mul.gt.0.1d-2)stop'**** FBKINAD_jac2:hstep_mul too large'

cccc  kincr = kpar(1)
      do i = 1,npar_act
         kpar(i) = kpar(i) + kincr
      enddo

      do i = 1,neq
         jact(i) = 1
         skal(i) = 1.d0
      enddo

      CALL FBKINAD_COP001(eps,nstrn,1,epsh)
      CALL FBKINAD_COP001(para,nparh,1,parah)
      CALL FBKINAD_COP001(y,neq,1,yh)
      nhisH = nhis-4
      CALL FBKINAD_COP001(his1,nhisH,1,his1h)


      if (isteu .eq.  1)  then
          no2 = neq
      else if (isteu .eq.  2)  then
          no2 = nstrn
      else if (isteu .eq. 3)  then
          no2 = npar_act
      else if (isteu .eq. 4)  then
          no2 = nhisH
      endif

c...loop over unknowns

      do 100 ieq = 0,no2
        if (isteu .eq. 1)  CALL FBKINAD_COP001(yh,neq,1,y)
        if (isteu .eq. 2)  CALL FBKINAD_COP001(epsh,nstrn,1,eps)
        if (isteu .eq. 3)  CALL FBKINAD_COP001(parah,nparh,1,para)
        if (isteu .eq. 4)  CALL FBKINAD_COP001(his1h,nhisH,1,his1)

c...Prepare for numerical differentiation

        if (ieq .eq. 0)  then
           if (isteu .eq. 1) lsw = 1
           if (isteu .eq. 2) lsw = 2
           if (isteu .eq. 3) lsw = 5
           if (isteu .eq. 4) lsw = 7
        else if (ieq .gt. 0)  then
c...Stoeren der Verzerunngen
            if (isteu .eq. 2) then
                hstep = abs(eps(ieq))*hstep_mul
                hstep = max(hstep_min,hstep)
                eps(ieq) = eps(ieq) + hstep
c...Stoeren des Unbekannten-Vektors Y
            else  if (isteu .eq. 1) then
                hstep = abs(y(ieq))*hstep_mul
                hstep = max(hstep_min,hstep)
                y(ieq) = y(ieq) + hstep
            else  if (isteu .eq. 3) then
                hstep = abs(para(kpar(ieq)-kincr))*hstep_mul
                hstep = max(hstep_min,hstep)
                para(kpar(ieq)-kincr) = para(kpar(ieq)-kincr) + hstep
            else  if (isteu .eq. 4) then
                hstep = abs(his1(ieq))*hstep_mul
                hstep = max(hstep_min,hstep)
                his1(ieq) = his1(ieq) + hstep
            endif
            lsw = -1
        endif

cc. Testen
      detff = 1.d0
cc    detff = eps(1) + eps(2) + eps(3)
cc   detff = 5.d0
c...Gradient and Jacobian
      ifail = 0
c-------------------------------------------
c...Prepare input data for iteration
c-------------------------------------------
      nlin   = int(para(nparh-7))
      ltes   = int(para(nparh-6))
      istep  = 1

      CALL FBKINAD_HIS1 (eps,epsn,his1,nhis,nstrn,neq,
     &                 deveps,deveps_kme,  treps,
     &                 epsv_kme,Y_his,plas,epspl_kme, epspl, epsv,
     &                 Qcap_kme,dotlam_kme,xJ1_kme,
     &              xJ2Inv_kme, xJ3Inv_kme,timef, para,
     &              NRotate, epsn_1, xA,gg_kme,d_kme,
     &              dotlamd_kme, Qcad_kme)

c...Tensoren evtl. drehen
      if ( NRotate .eq. 1  .and. abs(angle) .gt. 1.d-16 ) then
cc           CALL FBKINAD_ROTATE_AROUND_Z(epspl_kme ,nstrn, angle)
             CALL FBKINAD_ROTATE_AROUND_Z(xA        ,nstrn, angle)
             NRotate = NRotate + 1
      end if


c....Angel zeta
  99   continue
       CALL FBKINAD_ANGLE (nstrn, xA ,epsn,zeta,epsn_1)

      if (NRotate .eq. 2 .and. zeta .gt. 0.5)  then
          ltes   = int(para(nparh))
cd          if (ltes .gt. 0)   goto 99
      endif

      if (NRotate .gt. 1)  then
          NRotate = NRotate
      endif


cc    CALL FBKINAD_COP001 (epspl,nstrn,1,Y_his)
      Y_his(neq) = 0.d0
cd      stop '**** FBKINAD_jac2-1'

      CALL FBKINAD_RES (para ,npar_act  ,Y_his,lsw ,nstrn,
     &                 xjac,res ,res_norm,neq,twoG, compar,Yield,
     &                 deveps,deveps_kme,treps, Xi,
     &                 phif,xN, istep,xtrnorm,dtime,
     &                 epsv_kme, st,stnorm,xJ1,xJ2tr,
     &                 deps_res,deps_Y,skal,h     ,dY_h  ,
     &                 jact  ,deps_h ,epspl_kme,
     &                 jfile  ,ifail,detff,epsv,temp,tempn,
     &                 dotlam_kme, dotlam, Qcap_kme ,Qcap,xJ1_kme,
     &                 xJ2Inv_kme, xJ3Inv_kme,tau,
     &                 energy, imix, sigvol, xc,
     &                 verbsgp,ndm,lpv,grepsv,ffn,iffn,
     &                 NRotate,  zeta,timef, stAstnorm,
     &                 Theta, xA ,epsbar,gg_kme, gg, ggLowerBound_exact,
     &                 Qcapg,fmic2,d_kme, d_iso, dotlamd_kme,
     &                 Qcad_kme, Qcad,dotlamd,dD_res)


        if (ifail .gt. 0)  then
          write(jfile,fmt='(''**** FBKINAD_jac2: ifail =  '',i4)')ifail
          goto 55
        endif

        if (ieq .eq. 0)  then
           CALL FBKINAD_COP001(res,neq,1,resh)
           if (isteu .eq. 1)  then
             CALL FBKINAD_COP001(xjac,neq,neq,dres_ana)
           else if (isteu .eq. 2)  then
             CALL FBKINAD_COP001(deps_res,neq,nstrn+1,dres_ana)
           else if (isteu .eq. 3)   then
cc           CALL FBKINAD_COP001(dk_res,neq,npar_act,dres_ana)
cc         else if (isteu .eq. 4)   then
cc           CALL FBKINAD_COP001(dk_res,neq,nhisH,dres_ana)
           endif
        else
           do j = 1,neq
           dres_num(ind(j,ieq,neq)) = (res(j)-resh(j))/hstep
           enddo
        endif
 100  continue

c..... Write residual vector and jacobian
        do i = 1,npar_act
           kpar(i) = kpar(i) - kincr
        enddo
        if (isteu .eq. 2 .or. isteu .eq. 4) then
         write(jfile,fmt='(10x,16(i3,15x))')(j,j=1,no2)
        else if (isteu .eq. 3)  then
         write(jfile,fmt='(10x,16(i3,15x))')(kpar(j),j=1,npar_act)
        endif
        write(jfile,fmt='(/,4x,'' Jacobian analytical '')')
cccccc   if (no .eq. nstrn) then
            do i = 1,neq
                  write(jfile,fmt='(1x,i3,16(1pe18.9))')
     &            i,(dres_ana(ind(i,j,neq)),j=1,no2)
             end do

          write(jfile,fmt='(/,4x,'' Jacobian numerically'')')
          do i = 1,neq
                  write(jfile,fmt='(1x,i3,16(1pe18.9))')
     &            i,(dres_num(ind(i,j,neq)),j=1,no2)
          end do
ccccc    endif

 55   continue
      close(1)
      close(2)
      close(3)
      close(4)
      close(5)

      stop '***** end of FBKINAD_jac2'
ccc   return
      end




c*********************************************************************
      FUNCTION FBKINAD_NORM(a,nstrn)
c*********************************************************************
c     calcutates norm of deviatoric tensor a
c*********************************************************************
      implicit double precision (a-h,o-z)
      double precision FBKINAD_norm,  FBKINAD_dot
      dimension a(nstrn)

      if (nstrn .eq. 1) then
          stop '**** FBKINAD_norm: nstrn = 1'
ccc       FBKINAD_norm = a(1)*(1.d0 - facd)*sqrt(2.d0/3.d0)
      else
          FBKINAD_norm = sqrt(FBKINAD_dot(a,a,nstrn))
      endif

      return
      end


c*********************************************************************
      SUBROUTINE FBKINAD_EXP(x,f,fs)
c*********************************************************************
c     calcutates
c*********************************************************************
      implicit double precision (a-h,o-z)

      tolx = 100.d0
cc    tolx = 0.d0
      if (x .gt. 0.d0)  then

        if (x .gt. tolx)  then
             ftolx  = exp(tolx)
             ftolx2 = 1.d0 + tolx + tolx*tolx/2.d0
     &              + tolx*tolx*tolx/(2.d0*3.d0)  ! + x*x*x*x/(2*3*4)
             delf = ftolx - ftolx2

             fs = 1.d0 + x + x*x/2.d0    ! +  x*x*x/(2.d0*3)
             f  = fs +  x*x*x/(2.d0*3.d0)   ! +  x*x*x*x/(2.d0*3*4)
             f  = f + delf
         else
             f  = exp(x)
             fs = f
         endif
      else
         if (x .lt. -300.d0)  then
             f=0.d0
         else
             f  = exp(x)
         endif
         fs = f
      endif

      return
      end



c********************************************************************
      FUNCTION FBKINAD_DOT(a,b,nstrn)
c********************************************************************
c     calcutates inner product of a and b tensors
c********************************************************************
      implicit double precision (a-h,o-z)
      double precision FBKINAD_norm,  FBKINAD_dot
      dimension a(nstrn),b(nstrn)

      sum = 0.d0
      do i = 1,nstrn
         sum = sum + a(i)*b(i)
      enddo
      if (nstrn .gt. 3)  then
          sum = sum + a(4)*b(4)
      endif
      if (nstrn .gt. 4)  then
         sum = sum + a(5)*b(5)
         sum = sum + a(6)*b(6)
      endif

      FBKINAD_dot = sum

      return
      end





c**********************************************************************
      SUBROUTINE FBKINAD_MULT (A,B,C,nstrn)
c**********************************************************************
c.....Multiply two tensors A * B = C,  where A=B
c**********************************************************************
      implicit double precision (a-h,o-z)
      double precision FBKINAD_dot,FBKINAD_norm,FBKINAD_3tr
      dimension A(nstrn),B(nstrn),C(nstrn)
      dimension D(6),DH(3,3),AH(3,3),BH(3,3)
      if (nstrn .eq. 3)  then
          C(1) = A(1)*B(1)
          C(2) = A(2)*B(2)
          C(3) = A(3)*B(3)
      else if (nstrn .eq. 4)  then
          C(1) = A(1)*B(1) + A(4)*B(4)
          C(2) = A(2)*B(2) + A(4)*B(4)
          C(3) = A(3)*B(3)
          C(4) = A(1)*B(4) + A(4)*B(2)
      else
          AH(1,1) = A(1)
          AH(2,2) = A(2)
          AH(3,3) = A(3)
          AH(1,2) = A(4)
          AH(2,3) = A(5)
          AH(1,3) = A(6)
          AH(2,1) = AH(1,2)
          AH(3,2) = AH(2,3)
          AH(3,1) = AH(1,3)

          BH(1,1) = B(1)
          BH(2,2) = B(2)
          BH(3,3) = B(3)
          BH(1,2) = B(4)
          BH(2,3) = B(5)
          BH(1,3) = B(6)
          BH(2,1) = BH(1,2)
          BH(3,2) = BH(2,3)
          BH(3,1) = BH(1,3)

          do i = 1,3
          do j = 1,3
             dh(i,j) = 0.d0
             do k = 1,3
                dh(i,j) = dh(i,j) + ah(i,k)*bh(k,j)
             enddo
          enddo
          enddo
ccc       CALL FBKINAD_COP001(D,nstrn,1,C)

          C(1) =  DH(1,1)
          C(2) =  DH(2,2)
          C(3) =  DH(3,3)
          C(4) = (DH(1,2) + DH(2,1))/2.d0
          C(5) = (DH(2,3) + DH(3,2))/2.d0
          C(6) = (DH(1,3) + DH(3,1))/2.d0

      endif
      return
      end

c*******************************************************************
      FUNCTION FBKINAD_3TR (A,B,C,nstrn)
c*******************************************************************
c.....Calculate tr(A B C)
c*******************************************************************
      implicit double precision (a-h,o-z)
      double precision FBKINAD_dot,FBKINAD_norm,FBKINAD_3tr
      dimension A(nstrn),B(nstrn),C(nstrn)
      dimension AA(6)
      CALL FBKINAD_MULT (A,B,AA,nstrn)
      FBKINAD_3tr = (FBKINAD_dot(AA,C,nstrn))
      return
      end

C*******************************************************************
C
      SUBROUTINE FBKINAD_COP001(a,m,n,r)
C
C********************************************************************
C
C     PROGRAMMBESCHREIBUNG:
C
C     R(M,N) = A(M,N)
C
C     VERZEICHNIS:     FEAP/FEABA
C
C     PARAMETER:
C
C     A      (E)    MATRIX MIT M ZEILEN UND N SPALTEN
C     M      (E)    ANZAHL DER ZEILEN
C     N      (E)    ANZAHL DER SPALTEN
C     R      (A)    MATRIX MIT M ZEILEN UND N SPALTEN
C
C*******************************************************************
      IMPLICIT DOUBLE PRECISION (A-H,O-Z)
      DIMENSION A(M*N),R(M*N)
      MN =M*N
      DO 1 I=1,MN
    1 R(I)=A(I)
      RETURN
      END

c ----------------------------------------------------------------------
c
      SUBROUTINE FBKINAD_PZEROD(v,nn)
c.... zero real*8 array
c
      real*8 v(nn)
      do 100 n = 1,nn
100   v(n) = 0.0
      return
      end

c**********************************************************************
      SUBROUTINE FBKINAD_CONVM (A,AH,nstrn)
c**********************************************************************
c.....convert vector (A) to matrix (AH)
c**********************************************************************
      implicit double precision (a-h,o-z)
      double precision FBKINAD_dot,FBKINAD_norm,FBKINAD_3tr
      dimension A(nstrn),AH(3,3)
      if (nstrn .eq. 4)  then
          AH(1,1) = A(1)
          AH(2,2) = A(2)
          AH(3,3) = A(3)
          AH(1,2) = A(4)
          AH(2,3) = 0.0
          AH(1,3) = 0.0
          AH(2,1) = AH(1,2)
          AH(3,2) = AH(2,3)
          AH(3,1) = AH(1,3)
      else if (nstrn .eq. 6)  then
          AH(1,1) = A(1)
          AH(2,2) = A(2)
          AH(3,3) = A(3)
          AH(1,2) = A(4)
          AH(2,3) = A(5)
          AH(1,3) = A(6)
          AH(2,1) = AH(1,2)
          AH(3,2) = AH(2,3)
          AH(3,1) = AH(1,3)
      endif

      return
      end


c******************************************************************
C>    @author R.M
C>    @date Paderborn, 02.01.2013
C>
C>    Initialisierung und Entwicklung des Last-winkels alpha
C>
C>
C>    Fuer JEDES Inkrement
C>    eps_inel=sum(i=1,3) lambda_i*n_i(x)n_i
C>
C>
C>    @param[in] nstrn Dimension der Dehnungen, Anisotropietensor, etc.
C>    @param[in] NRotate Indikator ob vor- oder nach- Versuch,
C>                   funktioniert bisher nur fuer genau einen vorVersuch
C>    @param[in] xA Anisotropietensor
c***********************************************************************
      SUBROUTINE FBKINAD_ANGLE (nstrn, xA ,epsn,zeta,epsn_1)
c********************************************************************
c     Compute loading angle
c********************************************************************
      implicit double precision (a-h,o-z)
      common /paraxuma/ iexv, angle, i1, i2, i3, r1, r2, r3
      parameter (nstrh=6, nparh=31)
      double precision FBKINAD_norm, FBKINAD_DOT
      dimension  xA(nstrn),
     &           eigenvek(3,3), para(nparh),
     &           epsn(nstrn), epsn_1(nstrn)
      dimension  xAm_kme(3,3), xAm_eigw(3), xA_eigvek(3,3),
     &           deleps(nstrh), delepsm(3,3),
     &           delepsm_eigvek(3,3), delepsm_eigwert(3),
     &           delepsm_max(3,3),  vek1(3), vek2(3)
      data d05,d1,d2,d3,d4/0.5d0,1.d0,2.d0,3.d0,4.d0/


      if (xA(1) .ge. 0.5) then
           xA(1) = xA(1)
      endif

c....xA ist bereits gedreht

         CALL FBKINAD_CONVM  (xA ,xAm_kme,nstrn)


c...Spectral decomposition of plastic tensor
         CALL FBKINAD_COP001 (xAm_kme ,3,3, xA_eigvek)

c.......in xA_eigvek stehen die Eigenvektoren spaltenweise
         CALL FBKINAD_SPEC3D (xA_eigvek, xAm_eigw, irot)

         index_xA_max = 0
         xA_max = 0.0
         do j = 1,3
           if ( abs(xAm_eigw(j)) .ge. abs(xA_max) ) then
               index_xA_max = j
               xA_max = xAm_eigw(j)
           endif
         enddo


c----------------------------------------------------------------------
c.... Load inkrement:  del eps = eps_n+1 - eps_n
         do i=1, nstrn
            deleps(i)=epsn(i)-epsn_1(i)
         enddo

c..... del eps_max bestimmen:

         CALL FBKINAD_CONVM  (deleps,delepsm,nstrn)
         CALL FBKINAD_COP001 (delepsm, 3,3, delepsm_eigvek)
         CALL FBKINAD_SPEC3D (delepsm_eigvek,delepsm_eigwert,
     &                       irot_delepsm)

         index_deleps_max = 0
         deleps_max = 0.0
         do j = 1,3
           if ( abs(delepsm_eigwert(j)) .ge. abs(deleps_max) ) then
               index_deleps_max = j
               deleps_max = delepsm_eigwert(j)
           endif
         enddo

c...Winkel zeta zwischen den Hauptrichtungen berechnen:
c... dele eps_max und ..: (3D)

cd  Dammann: 28.01.2013: Falls Sum(xA_ij)=0 Zeta = 1 setzen!
         xsum_Aij=0.d0
         do iAij=1,nstrn
           xsum_Aij=xsum_Aij+abs(xA(iAij))
         enddo
         if (xsum_Aij .eq. 0.d0) then
           index_xA_max=index_deleps_max
         endif


         do j= 1,3
           vek1(j) = xA_eigvek(j,index_xA_max)
           vek2(j) = delepsm_eigvek(j,index_deleps_max)
         enddo
         zeta  = FBKINAD_DOT(vek1, vek2, 3)
cc       zeta2 = FBKINAD_DOT(delepsm_eigvek(1,index_deleps_max),
cc   &                       xA_eigvek(1,index_xA_max),3)

         zeta = zeta/
     &      (FBKINAD_NORM(vek1,3) * FBKINAD_NORM(vek2,3) )

      return
      end



c---------------------------------------------------------------------!
      SUBROUTINE FBKINAD_SPEC3D(v,d,rot)
c---------------------------------------------------------------------!
c      Function : compute eigenvalues and vectors for a 3 x 3 symmetric matrix
c---------------------------------------------------------------------!
c      Input    : v(3,3) - matrix with initial values (only upper half used)
c---------------------------------------------------------------------!
c      Output   : v(3,3) - matrix of eigenvectors (by column)
c                 d(3)   - eigenvalues associated with columns of v
c                 rot    - number of rotations to diagonalize
c---------------------------------------------------------------------!
c      Remarks  : Storage done as follows:
c                 | v(1,1) v(1,2) v(1,3) |     |  d(1)  a(1)  a(3)  |
c                 | v(2,1) v(2,2) v(2,3) |  =  |  a(1)  d(2)  a(2)  |
c                 | v(3,1) v(3,2) v(3,3) |     |  a(3)  a(2)  d(3)  |
c                 Transformations performed on d(i) and a(i) and v(i,j) become
c                 the eigenvectors. Thus, the original array is destroyed!
c---------------------------------------------------------------------!
c      Refernces: * Golub, G.H. & van Loan, C.F.: Matrix Comutations,
c                   Johns Hopkins University Press (London), 3.ed. (1996)
c                 * Schwarz, H.R.: Numerische Mathematik, Teubner Verlag
c                   (Stuttgart), 4.ed. (1997)
c                 * Bathe, K.-J.: Finite Element Methoden, Springer
c                   (Berlin), 1.ed. (1990)
c----------------------------------------------------------------------!
c      Version  : 18.11.98
c      Changed  : AM
c----------------------------------------------------------------------!

cc    USE precisn
cc    USE numbers
cc    IMPLICIT NONE

c      INTEGER(ilo)                     :: rot,its,i,j,k
c     REAL   (idb)                     :: g,h,aij,sm,thresh,t,c,s,tau
c     REAL   (idb), DIMENSION(3  )     :: d,a,b,z
c     REAL   (idb), DIMENSION(3,3)     :: v

      INTEGER rot,its,i,j,k
      double precision   g,h,aij,sm,thresh,t,c,s,tau,z0_1
      REAL*8   d(3),a(3),b(3),z(3)
      REAL*8   v(3,3)
      real*8   p011idb, p100idb, z1_1, z2_1, z4_1
      integer  i1_ilo
c...Sortieren (RM)
      DOUBLE PRECISION  EIVEC2(3,3), WERTR2(3), WMAX
      INTEGER imax, imit, imin, ih ! ,i, j, k,


      z0_1 = 0.d0
      p011idb = 0.011d0
      p100idb  = 100.d0
      z1_1      = 1.d0
      z2_1      = 2.d0
      z4_1      = 4.d0
      i1_ilo     = 1

c-----move array into one-d arrays
      a(1)=v(1,2)
      a(2)=v(2,3)
      a(3)=v(3,1)
      DO i=1,3
       d(i)=v(i,i)
       b(i)=d(i)
       z(i)=z0_1
       DO j=1,3
        v(i,j)=z0_1
       ENDDO !j
       v(i,i)=z1_1
      ENDDO !i

      rot=z0_1

      DO its=1,50
c------set convergence test and threshold
       sm=DABS(a(1))+DABS(a(2))+DABS(a(3))
       IF(sm.EQ.z0_1) then
          goto 900   ! RETURN
       endif

       IF(its.LT.z4_1) THEN
        thresh=p011idb*sm
       ELSE
        thresh=z0_1
       ENDIF
c------perform sweeps for rotations
       DO i=1,3
        j=MOD(i,3) + i1_ilo
        k=MOD(j,3) + i1_ilo
        aij=a(i)
        g  =p100idb*DABS(aij)
        IF(DABS(d(i))+g.NE.DABS(d(i)).OR.DABS(d(j))+g.NE.DABS(d(j)))THEN
         IF(DABS(aij) .GT. thresh) THEN
          a(i)=z0_1
          h   =d(j)-d(i)
          if(DABS(h)+g.EQ.DABS(h)) THEN
           t=aij/h
          ELSE
           t = DSIGN(z2_1,h/aij)/(DABS(h/aij) +
     &                      DSQRT(z4_1+(dabs(h/aij))**z2_1))
          ENDIF
c---------set rotation parameters
          c   =z1_1/DSQRT(z1_1+t*t)
          s   =t*c
          tau =s/(z1_1+c)
c---------rotate diagonal terms
          h   =t*aij
          z(i)=z(i)-h
          z(j)=z(j)+h
          d(i)=d(i)-h
          d(j)=d(j)+h
c---------rotate off-diagonal terms
          h   =a(j)
          g   =a(k)
          a(j)=h+s*(g-h*tau)
          a(k)=g-s*(h+g*tau)
c---------rotate eigenvectors
          DO k=1,3
           g     =v(k,i)
           h     =v(k,j)
           v(k,i)=g-s*(h+g*tau)
           v(k,j)=h+s*(g-h*tau)
          ENDDO !k

          rot=rot+z1_1

         ENDIF
        ELSE
        a(i)=z0_1
        ENDIF
       ENDDO !i

c------update the diagonal terms
       DO i =1,3
        b(i)=b(i)+z(i)
        d(i)=b(i)
        z(i)=z0_1
       ENDDO !i

      ENDDO !its

      return

c...Sortieren nach Groesse  (RM)
 900  continue


c...Sortieren nach Groesse

      do i = 1,3
         wertr2(i) = d(i)
      do j = 1,3
         eivec2(i,j) = v(i,j)
      enddo
      enddo

      imax = 1
      imit = 2
      imin = 3
      wmax = 0.0d0
      do i = 1,3
      if (wertr2(i) .gt. wmax) then
           imax = i
           j = 1+mod(i,3)
           k = 1+mod(j,3)
           wmax = wertr2(i)
           if (wertr2(j) .gt. wertr2(k)) then
               imin = k
               imit = j
           else
               imin = j
               imit = k
           endif
      endif
      enddo

      do i = 1,3
       if (i .eq. 1)   ih = imax
       if (i .eq. 2)   ih = imit
       if (i .eq. 3)   ih = imin
       d(i) = wertr2(ih)
       do k = 1,3
       v(k,i) = eivec2(k,ih)
       enddo
      enddo

      return

      END  !  SUBROUTINE SPEC3D
c----------------------------------------------------------------------!
c***********************************************************************
       SUBROUTINE FBKINAD_VOIGT_TO_INDEX(cm,cm_index,i)
c***********************************************************************
c***********************************************************************
        implicit double precision (a-h,o-z)
        dimension cm_index(3,3,3,3), cm(6,6)

        if (i .eq. 1) then
        CALL FBKINAD_PZEROD (cm_index,3*3*3*3)
        cm_index(1,1,1,1) = cm(1,1)
        cm_index(1,1,2,2) = cm(1,2)
        cm_index(1,1,3,3) = cm(1,3)
        cm_index(1,1,1,2) = cm(1,4)
        cm_index(1,1,2,3) = cm(1,5)
        cm_index(1,1,3,1) = cm(1,6)
        cm_index(2,2,1,1) = cm(2,1)
        cm_index(2,2,2,2) = cm(2,2)
        cm_index(2,2,3,3) = cm(2,3)
        cm_index(2,2,1,2) = cm(2,4)
        cm_index(2,2,2,3) = cm(2,5)
        cm_index(2,2,3,1) = cm(2,6)
        cm_index(3,3,1,1) = cm(3,1)
        cm_index(3,3,2,2) = cm(3,2)
        cm_index(3,3,3,3) = cm(3,3)
        cm_index(3,3,1,2) = cm(3,4)
        cm_index(3,3,2,3) = cm(3,5)
        cm_index(3,3,3,1) = cm(3,6)
        cm_index(1,2,1,1) = cm(4,1)
        cm_index(1,2,2,2) = cm(4,2)
        cm_index(1,2,3,3) = cm(4,3)
        cm_index(1,2,1,2) = cm(4,4)
        cm_index(1,2,2,3) = cm(4,5)
        cm_index(1,2,3,1) = cm(4,6)
        cm_index(2,3,1,1) = cm(5,1)
        cm_index(2,3,2,2) = cm(5,2)
        cm_index(2,3,3,3) = cm(5,3)
        cm_index(2,3,1,2) = cm(5,4)
        cm_index(2,3,2,3) = cm(5,5)
        cm_index(2,3,3,1) = cm(5,6)
        cm_index(3,1,1,1) = cm(6,1)
        cm_index(3,1,2,2) = cm(6,2)
        cm_index(3,1,3,3) = cm(6,3)
        cm_index(3,1,1,2) = cm(6,4)
        cm_index(3,1,2,3) = cm(6,5)
        cm_index(3,1,3,1) = cm(6,6)


        cm_index(1,1,2,1) = cm_index(1,1,1,2)
        cm_index(1,1,3,2) = cm_index(1,1,2,3)
        cm_index(1,1,1,3) = cm_index(1,1,3,1)



        cm_index(2,2,2,1) = cm_index(2,2,1,2)
        cm_index(2,2,3,2) = cm_index(2,2,2,3)
        cm_index(2,2,1,3) = cm_index(2,2,3,1)



        cm_index(3,3,2,1) = cm_index(3,3,1,2)
        cm_index(3,3,3,2) = cm_index(3,3,2,3)
        cm_index(3,3,1,3) = cm_index(3,3,3,1)
        cm_index(2,1,1,1) = cm_index(1,2,1,1)
        cm_index(2,1,2,2) = cm_index(1,2,2,2)
        cm_index(2,1,3,3) = cm_index(1,2,3,3)
        cm_index(1,2,2,1) = cm_index(1,2,1,2)
        cm_index(2,1,1,2) = cm_index(1,2,1,2)
        cm_index(2,1,2,1) = cm_index(1,2,1,2)

        cm_index(1,2,3,2) = cm_index(1,2,2,3)
        cm_index(2,1,3,2) = cm_index(1,2,2,3)
        cm_index(2,1,2,3) = cm_index(1,2,2,3)

        cm_index(1,2,1,3) = cm_index(1,2,3,1)
        cm_index(2,1,1,3) = cm_index(1,2,3,1)
        cm_index(2,1,3,1) = cm_index(1,2,3,1)

        cm_index(3,2,1,1) = cm_index(2,3,1,1)
        cm_index(3,2,2,2) = cm_index(2,3,2,2)
        cm_index(3,2,3,3) = cm_index(2,3,3,3)

        cm_index(2,3,2,1) = cm_index(2,3,1,2)
        cm_index(3,2,2,1) = cm_index(2,3,1,2)
        cm_index(3,2,1,2) = cm_index(2,3,1,2)

        cm_index(2,3,3,2) = cm_index(2,3,2,3)
        cm_index(3,2,3,2) = cm_index(2,3,2,3)
        cm_index(3,2,2,3) = cm_index(2,3,2,3)

        cm_index(2,3,1,3) = cm_index(2,3,3,1)
        cm_index(3,2,1,3) = cm_index(2,3,3,1)
        cm_index(3,2,3,1) = cm_index(2,3,3,1)

        cm_index(1,3,1,1) = cm_index(3,1,1,1)
        cm_index(1,3,2,2) = cm_index(3,1,2,2)
        cm_index(1,3,3,3) = cm_index(3,1,3,3)

        cm_index(3,1,2,1) = cm_index(3,1,1,2)
        cm_index(1,3,2,1) = cm_index(3,1,1,2)
        cm_index(1,3,1,2) = cm_index(3,1,1,2)

        cm_index(3,1,3,2) = cm_index(3,1,2,3)
        cm_index(1,3,3,2) = cm_index(3,1,2,3)
        cm_index(1,3,2,3) = cm_index(3,1,2,3)

        cm_index(3,1,1,3) = cm_index(3,1,3,1)
        cm_index(1,3,1,3) = cm_index(3,1,3,1)
        cm_index(1,3,3,1) = cm_index(3,1,3,1)

        elseif (i .eq. 2) then
        cm(1,1) = cm_index(1,1,1,1)
        cm(1,2) = cm_index(1,1,2,2)
        cm(1,3) = cm_index(1,1,3,3)
        cm(1,4) = cm_index(1,1,1,2)
        cm(1,5) = cm_index(1,1,2,3)
        cm(1,6) = cm_index(1,1,3,1)
        cm(2,1) = cm_index(2,2,1,1)
        cm(2,2) = cm_index(2,2,2,2)
        cm(2,3) = cm_index(2,2,3,3)
        cm(2,4) = cm_index(2,2,1,2)
        cm(2,5) = cm_index(2,2,2,3)
        cm(2,6) = cm_index(2,2,3,1)
        cm(3,1) = cm_index(3,3,1,1)
        cm(3,2) = cm_index(3,3,2,2)
        cm(3,3) = cm_index(3,3,3,3)
        cm(3,4) = cm_index(3,3,1,2)
        cm(3,5) = cm_index(3,3,2,3)
        cm(3,6) = cm_index(3,3,3,1)
        cm(4,1) = cm_index(1,2,1,1)
        cm(4,2) = cm_index(1,2,2,2)
        cm(4,3) = cm_index(1,2,3,3)
        cm(4,4) = cm_index(1,2,1,2)
        cm(4,5) = cm_index(1,2,2,3)
        cm(4,6) = cm_index(1,2,3,1)
        cm(5,1) = cm_index(2,3,1,1)
        cm(5,2) = cm_index(2,3,2,2)
        cm(5,3) = cm_index(2,3,3,3)
        cm(5,4) = cm_index(2,3,1,2)
        cm(5,5) = cm_index(2,3,2,3)
        cm(5,6) = cm_index(2,3,3,1)
        cm(6,1) = cm_index(3,1,1,1)
        cm(6,2) = cm_index(3,1,2,2)
        cm(6,3) = cm_index(3,1,3,3)
        cm(6,4) = cm_index(3,1,1,2)
        cm(6,5) = cm_index(3,1,2,3)
        cm(6,6) = cm_index(3,1,3,1)
        endif
       return
          end
c**********************************************************************
      SUBROUTINE FBKINAD_CONMV (DH,C,nstrn)
c**********************************************************************
c.....convert matrix (DH) to vector (C)
c**********************************************************************
      implicit double precision (a-h,o-z)
      double precision FBKINAD_dot,FBKINAD_norm,FBKINAD_3tr
      dimension C(nstrn),DH(3,3)
      if (nstrn .eq. 4)  then
          C(1) =  DH(1,1)
          C(2) =  DH(2,2)
          C(3) =  DH(3,3)
          C(4) = (DH(1,2) + DH(2,1))/2.d0
      else if (nstrn .eq. 6)  then
          C(1) =  DH(1,1)
          C(2) =  DH(2,2)
          C(3) =  DH(3,3)
          C(4) = (DH(1,2) + DH(2,1))/2.d0
          C(5) = (DH(2,3) + DH(3,2))/2.d0
          C(6) = (DH(1,3) + DH(3,1))/2.d0
      endif

      return
      end


c********************************************************************
c******************************************************************
C>    @author C.Dammann
C>    @date Paderborn, 21.5.2012
C>
C>    calcutates Rotation of a matrix around the z-axis q*a*qtransp
C>
C>    @param[in,out] din matrix being rotated
C>    @param[in] dimension
C>    @param[in] angle in radiants
c********************************************************************
      SUBROUTINE FBKINAD_ROTATE_AROUND_Z (din,nstrn,angle)
c********************************************************************
c     calcutates Rotation of a matrix din  ??? RM
c     around the z-axis q*a*qtransp
c********************************************************************
      implicit double precision (a-h,o-z)
      parameter(nstrnh=3, nstrh=6)
      dimension din(nstrn)
c....Hilfsfelder
      dimension a(nstrnh, nstrnh),qa(nstrnh,nstrnh),
     &          qaqt(nstrnh, nstrnh), qt(nstrnh,nstrnh),
     &          q(nstrnh,nstrnh)
C...alpha ist angle in Radianten
       pi    = dasin(1.d0)*2.d0
       alpha = angle*pi/180.d0

       CALL FBKINAD_PZEROD(a, nstrnh*nstrnh)
       CALL FBKINAD_PZEROD(q, nstrnh*nstrnh)
       CALL FBKINAD_PZEROD(qt, nstrnh*nstrnh)
       CALL FBKINAD_PZEROD(qa, nstrnh*nstrnh)
       CALL FBKINAD_PZEROD(qaqt, nstrnh*nstrnh)

       if (nstrn .eq. 4) then
         do i=1,3
           a(i,i)=din(i)
         enddo
         a(1,2)=din(nstrn)
       else if (nstrn .eq. 6) then
         do i=1,3
           a(i,i)=din(i)
         enddo
         a(1,2)=din(nstrn-2)
         a(1,3)=din(nstrn-1)
         a(2,3)=din(nstrn)
       endif

       q(1,1)=dcos(alpha)
       q(2,2)=dcos(alpha)
       q(3,3)=1.0
       q(1,2)=-dsin(alpha)
       q(1,3)=0.0
       q(2,1)=dsin(alpha)
       q(2,3)=0.0
       q(3,1)=0.0
       q(3,2)=0.0

       qt(1,1)=dcos(alpha)
       qt(2,2)=dcos(alpha)
       qt(3,3)=1.0
       qt(1,2)=dsin(alpha)
       qt(1,3)=0.0
       qt(2,1)=-dsin(alpha)
       qt(2,3)=0.0
       qt(3,1)=0.0
       qt(3,2)=0.0


       CALL FBKINAD_MATMAT(q, a, qa, nstrnh)
       CALL FBKINAD_MATMAT(qa, qt, qaqt, nstrnh)

       if (nstrn .eq. 4) then
         do i=1,3
           din(i)=qaqt(i,i)
         enddo
         din(nstrn)=qaqt(1,2)
       else if (nstrn .eq. 6) then
         do i=1,3
           din(i)=qaqt(i,i)
         enddo
         din(nstrn-2)=qaqt(1,2)
         din(nstrn-1)=qaqt(1,3)
         din(nstrn)=qaqt(2,3)
       endif

C...Falls Eintrag numerisch Null ist, auf Null setzen
       do i = 1, nstrn
         if ( abs(din(i)) .le. 1.d-16 ) then
         din(i) = 0.d0
         end if
       end do

      return
      end


c**********************************************************************
      SUBROUTINE FBKINAD_MATMAT (A,B,C,nstrn)
c**********************************************************************
c.....Multiply matrix by matrix A * B = C
c**********************************************************************
      implicit double precision (a-h,o-z)
      double precision FBKINAD_dot,FBKINAD_norm,FBKINAD_3tr
      dimension A(nstrn,nstrn),B(nstrn,nstrn),C(nstrn,nstrn)

          do i = 1,nstrn
          do j = 1,nstrn
             C(i,j) = 0.d0
             do k = 1,nstrn
                C(i,j) = C(i,j) + A(i,k)*B(k,j)
             enddo
          enddo
          enddo

      return
      end


      SUBROUTINE FBKINAD_4STDOTDOT2ST (AA, st, nstrn, AAst)
c********************************************************************
c     Compute AAst = AA:st st in 2ter stufe voigt, AA 4ter stufe
c********************************************************************
      implicit double precision (a-h,o-z)
      parameter  (nstrh=6)
      dimension  AA(3,3,3,3),stm(3,3),stA(nstrh),AAstm(3,3),AAst(nstrn),
     & st(nstrn)

      CALL FBKINAD_CONVM (st,stm,nstrn)
      CALL FBKINAD_PZEROD(AAst, nstrn)
      CALL FBKINAD_PZEROD(AAstm, 3*3)
      do i = 1,3
        do j = 1,3
          do k = 1,3
            do l = 1,3
              AAstm(i,j) = AAstm(i,j) + AA(i,j,k,l)*stm(k,l)
            enddo
          enddo
        enddo
      enddo
      CALL FBKINAD_CONMV (AAstm,AAst,nstrn)


      return
      end

