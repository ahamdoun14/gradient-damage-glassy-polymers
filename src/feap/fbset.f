C**C*DECK FBSET
C     VERZEICHNIS:        FEAP/FEABA
c***********************************************************************
      SUBROUTINE FBSET (jsw,imate,incr,isym,nhis,nhis3,iptyp,
     &                  nstrn,nq,npvpf5,tpvpf,
     &                  ieul,para,npar,ff,ffn,
     &                  his1,his2,plotv,nplotv,
     &                  sig,cm,detff,ifail,dtime,timef,temp,tempn,
     &                  npar_act,kpar,his3,dksig,dkff,dkffn,
     &                  energy, imix, sigvol, xc, dksigvol, 
     &                  verbsgp, ndm,lpv, 
     &                  fmic2   , ct21, ct32   ,  nmicf)     ! Micro-morph mit SET
c***********************************************************************
c
c     driver routine for models with Set-Hill  strains
c
c             ------   imate = 18    ------
c
c      jsw = 1: read input data
c      jsw = 2: prepare for iteration
c      jsw = 3: prepare for plot variables
c      jsw = 4: compute stresses and tangent
c      jsw = 5: compute partial parameter sensitivity
c      jsw = 6: compute total derivative of state variables
c
c          (c) R. Mahnken    (Bad Lippspringe)      Mar 07, 08
c          last modified
c           - loeschen von einigen Dateien          Mar 20, 08
c***********************************************************************
c     Subroutines:
c      fbset_ite: nonlinear iteration
c      fbeigb   : Eigenvals., tensor basis, derivative of tensor basis
c      fbsetj   : J_2 plasticity
c      fbset_tan: tangent modulus
c      fbset_tr : transforms vector from tensor basis to cartesian basis
c      fbset_p  : partner routine of fbset for para-id
c      fbset_in : prepare for feap
c      fbset_pp : prepare for plot variables
c      fbset_ip : insert plot variables
c***********************************************************************

      implicit double precision (a-h,o-z)
      parameter (nstrh = 6,nmicfh = 5) 
      dimension  ff(*), ffn(*), sig(*), cm(*),
     &           his1(*),his2(*), plotv(*),para(*), energy(*), 
     &           fmic2(*), ct21(*), ct32(*)
      dimension  kpar(*),his3(*),dksig(*),dkff(*),dkffn(*),
     & dksigvol(*), timef(*), verbsgp(*)
c...Local 
      dimension  sigh(nstrh), cmh(nstrh*nstrh), ct32h(nstrh*nmicfh), 
     &            ct21h(nstrh)
      character*10 tpvpf(*)
      common /kiofile/ ifile,jfile

c...inter: iptyp = 4 verwenden
      iptyph = 4

      goto (1,1,3,4,5,5) jsw

c***************************
c....read input data
c***************************
  1   continue
      CALL FBSET_IN(jsw,imate,para,nhis,incr,nhis3,iptyph,nq,npar,indp)
      return

c*********************************
c....prepare for plot variables
c*********************************
  3   continue
      itype = int(para(1))
      CALL FBSET_PP(npvpf5,tpvpf,iptyph,itype)
      return

c*********************************
c....comput stresses and tangent
c*********************************
  4   continue

      if (nmicf .gt. nmicfh)  stop'fbset: nmicfh zu klein'
      
      ieulset = 0  ! 4.12.2011
      nstr = 6
      CALL FBSET_IN(jsw,imate,para,nhis,incr,nhis3,iptyph,nq,npar,indp)
      CALL FBSET_ITE  (ieulset ,para   ,ff    ,ffn   ,his1   ,
     &                 his2    ,nhis   ,plotv ,npar  ,nplotv ,
     &                 sigh    ,cmh    ,plas  ,detff ,ifail  ,
     &                 nstr    ,dtime  ,timef ,temp  ,tempn  ,iptyph ,
     &                 tpvpf   ,energy ,imix  ,sigvol,xc     ,
     &                 incr    ,indp, dksigvol, verbsgp, ndm,
     &                 lpv     ,fmic2  ,ct21h ,ct32h,  nmicf)     ! Micro-morph mit SET, April 2020	 
	 
      if (ifail .gt. 0)   return 
      CALL FBSET_COP001 (sigh,nstrn,1,sig)
      CALL FBSET_COP001 (ct32h,nmicf,nstrn,ct32)
      CALL FBSET_COP001 (ct21h,nmicf,nstrn,ct21)
      if (nstrn .eq. 4)   then 
          do istrn = 1,4
          do jstrn = 1,4
             indh = (istrn-1)*nstr +jstrn
             ind  = (istrn-1)*nstrn+jstrn
             cm(ind) = cmh(indh) 
          enddo
          enddo

ccc       CALL FBSET_COP001 (cmh,nstrn,nstrn,cm)
      else
          CALL FBSET_COP001 (cmh,nstrn,nstrn,cm)
          CALL FBSET_COP001 (ct32h,nmicf,nstrn,ct32)
      endif

c...Push Forward bei rauemlicher Implementierung

      if (ieul .ne. 0)   then 
         CALL FBPULL1  (sig,sig,ff,nstrn)
         IF (nmicf .gt. 0) then 
         CALL FBPULL1  (ct32,ct32,ff,nstrn)
        CALL FBPULL1  (ct21,ct21,ff,nstrn)
         endif
         CALL FBPULL42 (cm,cm,ff,nstrn)
      endif

      return

c*********************************
c....parameter sensitivity
c*********************************
  5   continue

      isw = jsw - 3
      isp = (nstrn+nq)*npar_act+1
cc    CALL FBSET_P (ieul,para,ff,ffn,his1,his2,nhis,
cc   &              plas,nstrn,nq,sig,cm,detff,
cc   &  isw,kpar,npar_act,his3,dksig,dkff,dkffn,nhis3,his3(isp))

      return
      end

c***********************************************************************
      SUBROUTINE FBSET_ITE (ieul  ,para  ,ff    ,ffn   ,his1   ,
     &                     his2  ,nhis  ,plotv ,npar  ,nplotv ,
     &                     sig   ,cm    ,plas  ,detff ,ifail  ,
     &                     nstrn ,dtime ,timef ,temp  ,tempn ,iptyp  ,
     &                     tpvpf ,energy,imix  ,sigvol,xc     ,
     &                     incr  ,indp, dksigvol, verbsgp, ndm,
     &                     lpv   ,fmic2, ct21h ,ct32h,  nmicf)     ! Micro-morph mit SET	 
c***********************************************************************
c     compute stresses and tangent moduli
c***********************************************************************
      implicit double precision (a-h,o-z)
      parameter (nstarth = 10,nstrh=6)
      dimension  ff(3,3), ffn(3,3), sig(nstrn), cm(nstrn,nstrn),
     &           his1(nhis),his2(nhis),
     &           plotv(nplotv),para(*),energy(*)
      dimension  fmic2(nmicf+4), ct21h(nmicf,*),  ct32h(nmicf,*)     ! Micro-morph mit SET

      dimension  cpn(6), delff(3,3), xstart(nstarth), beta_detff(6),
     &           beta(6), ct32_ea(1,6),ct21_ea(1,6)
c...for fbset
      dimension bb(3,3),bb1(3,3),bbh(6),diib(6,6),deins(6),
     &          eps(6),cc(3,3),s(6) ,c(6),b(6),ffin(3,3)
      dimension bas(6*6),stretch(3),am(6,6),yn(3,3),
     &          eigval(3),dgm(6*6*3),dedlam(3),dedlamdlam(3),
     &          projP(6*6),projL(6*6*6),
     &          ea(3),da(3),fa(3), timef(2), verbsgp(ndm+1,lpv)
c...for fbprev, fbmis
      dimension epsn(6),ccn(3,3),sn(6) ,cn(6),bn(6),ffinn(3,3)  ! fbprev
      dimension basn(6*6),stretchn(3),ynn(3,3),
     &          eigvaln(3),
     &          ean(3),dan(3),fan(3)
      dimension  kpar(1),his3(1),dksig(1),dk_eps(1),dk_epsn(1),
     &           dksigvol(*)
      character*10 tpvpf(*)

      double precision fbset_norm,fbset_dot,fbset_det33mod,
     &                 fbset_det33

c...Trip (Schneidt)
      dimension  wphase(3)
      common /kiofile/ ifile,jfile
      common /keldata/ dm,n,ma,mct,iel,nel
      data d00,d05,d1,d2 / 0.0d0, 0.5d0,1.d0,2.d0/
      if (ieul .ne. 0)   then
        write(jfile,fmt='('' **** fbset: ieul_ite = '',i4,
     &                    '' wrong'')') ieul
        stop'**** fbset: ieul is wrong'
      endif

c...Set-Hill Exponent
      msh = para(npar) 

c....Get material type
      itype = para(1)

c...Get history variables cpn
cc    CALL FBSET_COP001 (his1,nstrn,1,cpn)

      ltes = 0
      if (ltes .gt. 0)  then
          if (ltes .gt. 1) then
           ff(1,1) = 1.1d0
           ff(3,1) = 0.75d0
           ff(2,2) = .9d0
           ff(3,3) = 1.07d0
           ff(1,2) = .5d0
           ff(3,2) = -.34d0
           ff(2,3) = .17d0
           ff(1,3) = .05d0
           detff = det33(ff)
          endif
cc          if (ltes .eq. 2)
cc     &    CALL MODL30 (5,ffn,ff,sigh,dmath,epsnh,epsh,epsvnh,epsvh,
cc     &                  sigh,para)

      endif
c....Initialization
cc    trcpn = cpn(1) + cpn(2) + cpn(3)
cc    if (trcpn .lt. 1.d-16)   then
cc        cpn(1) = d1
cc        cpn(2) = d1
cc        cpn(3) = d1
cc        cpn(4) = d00
cc        if (nstrn. eq.6)  then
cc            cpn(5) = d00
cc            cpn(6) = d00
cc        endif
cc        CALL FBSET_COP001 (cpn,nstrn,1,his1)
cc    endif

      do if = 1,3
      do jf = 1,3
         delff(if,jf) = ff(if,jf) - ffn(if,jf)
      enddo
      enddo

      if (ff(1,1) .ge. 1.6 ) then 
          ifail = ifail 
      endif

c...Loop over trial steps
      nsub1  = 1
      ntrial = 1

      CALL FBSET_PZEROD (xstart,nstarth)

      do 155 itrial = 1,ntrial
         if (ltes .gt. 0) write(jfile,FMT='(''**** ITRIAL = '',I4)')
     &                      ITRIAL

         if (itrial .eq. 1) then
             nsub = nsub1
         else
             nsub = nsub*2
         endif
         del_fac = 1./nsub
         ddtime  = dtime/nsub
         fact   = 0.d0
         dtimeh = 0.d0

c...Loop over subincrements
         do 154 isub = 1,nsub
cc       y_his(1) = beta
cc       y_his(2) = tau

         if (ltes .gt. 0) write(jfile,FMT='(''#### Isub = '',I4)')
     &                      Isub

         fact = fact + del_fac

         do if = 1,3
         do jf = 1,3
             ff(if,jf) = ffn(if,jf) + fact*delff(if,jf)
         enddo
         enddo
         dtimeh = dtimeh + ddtime

c....Right Cauchy Green tensor
      CALL FBRIGHTCG (ff,c,nstrn)
      CALL FBRIGHTCG (ffn,cn,nstrn)

c...(A) Cauchy Green strain
         istrain = 3
         if (istrain .eq. 1) then
            eps(1) = c(1)*d05-d05
            eps(2) = c(2)*d05-d05
            eps(3) = c(3)*d05-d05
            do i = 4,nstrn
               eps(i) = c(i)*d05
            enddo

            epsn(1) = cn(1)*d05-d05
            epsn(2) = cn(2)*d05-d05
            epsn(3) = cn(3)*d05-d05
            do i = 4,nstrn
               epsn(i) = cn(i)*d05
            enddo


c...(B) Cauchy Green strain computed with eigenbasis
         else if (istrain .eq. 2) then
c...Eigenvalues, tensor basis, derivative of tensorbasis
            CALL FBSET_EIGV2 (1,c,bas,eigval,detff,nstrn,icase,yn)
            stop '**** kset_ite: epsn not tested '
            CALL FBSET_EIGV2 (1,cn,basn,eigvaln,detffn,nstrn,icase,ynn)

c...Derivative of transformed strain
            do i = 1,3
               da(i) = 0.d0   ! falsch
               fa(i) = 0.d0
               ea(i) = eigval(i)
               ean(i) = eigvaln(i)
               dedlam(i) = 1.d0
               dedlamdlam(i) = 0.d0

            enddo

            CALL FBSET_EIGPROJ2 (bas,eigval,nstrn,icase,ea,da,fa,
     &                    dedlam,dedlamdlam,projP,projL,yn)

c...Transform  Strains
            CALL FBSET_TR(ea,eps,bas,nstrn)
            do i = 1,3
               eps(i) =  eps(i) - d1
            enddo
            do i = 1,nstrn
               eps(i) =  0.5d0*eps(i)
            enddo

c...(C) Hencky strains
         else if (istrain .eq. 3) then
c...Eigenvalues, tensor basis, derivative of tensorbasis
            CALL FBSET_EIGV2 (1,c,bas,eigval,detff,nstrn,icase,yn)
            CALL FBSET_EIGV2 (1,cn,basn,eigvaln,detffn,nstrn,icase,ynn)

c...Derivative of transformed strain
            xm = real(msh)
            do i = 1,3
cc              ea(i) = 0.5d0*log(eigval(i))
cc             dedlam(i) = 0.5d0/eigval(i)
cc             dedlamdlam(i) = - 0.5d0/(eigval(i)*eigval(i))
               if (msh .eq. 0)  then
                   ea(i) = 0.5d0*log(eigval(i))
                   ean(i) = 0.5d0*log(eigvaln(i))
               else
                   eigval(i) = max(1.d-12, eigval(i))
                   ea(i) = ((eigval(i)**(xm/d2) - 1.d0))/xm
                   eigvaln(i) = max(1.d-12, eigvaln(i))
                   ean(i) = ((eigvaln(i)**(xm/d2) - 1.d0))/xm
               endif

c...Miehe/Lambrecht, Eq(16,17,18)
               da(i) = eigval(i)**((xm/d2)-d1)
               fa(i) = d2*((xm/d2)-d1)*eigval(i)**((xm/d2)-d2)
               dedlam(i) = 0.5d0/eigval(i)   ! die Haelfte von da ???
               dedlamdlam(i) = - 0.5d0/(eigval(i)*eigval(i))
            enddo

            CALL FBSET_EIGPROJ2 (bas,eigval,nstrn,icase,ea,da,fa,
     &                    dedlam,dedlamdlam,projP,projL,yn)

c...Transform Strains
            CALL FBSET_TR(ea,eps,bas,nstrn)
            CALL FBSET_TR(ean,epsn,basn,nstrn)
         endif

c....Goto material routine

      jsw = 4
      CALL FBSET_PZEROD  (beta_detff,nstrn)
      CALL FBSET_PZEROD  (ct32_ea,nmicf*nstrn) ! Micro-morph mit SET
      CALL FBSET_PZEROD  (ct21_ea,nmicf*nstrn) ! Micro-morph mit SET

      tempx = tempn

      if (itype .lt. 10)  then
         CALL FBMIS (jsw,imate,incr,isym,nhis,nhis3,iptyp,
     &                 nstrn,nq,npvpf5,tpvpf,
     &                 para(indp),npar,eps,epsn,
     &                 his1,his2,plotv,nplotv,
     &                 beta,am,ifail,dtime,
     &                 npar_act,kpar,his3,dksig,dk_eps,dk_epsn,
     &                 energy,
     &                 imix, sigvol, xc, dksigvol, verbsgp, ndm, lpv, 
     &                 fmic2, ct21_ea, ct32_ea,  nmicf)     ! Micro-morph mit SET, April 2020	 
	 
      else  if (itype .lt. 20)  then
cc      CALL FBSETL (itype,para(indp),stretch,beta,his1(nstrn+1),
cc   &               his2(nstrn+1),am,his2(nstrn+3),ifail,sigv,val)
        stop '**** fbset:  fbsetl not activated'
      else  if (itype .lt. 30)  then
cc      CALL FBSETV (itype,para(indp),npar,stretch,beta,his1(nstrn+1),
cc   &               his2(nstrn+1),am,plas,ifail,sigv,val)
        stop '**** fbset:  fbsetv not activated'
      else  if (itype .lt. 40)  then
cc      CALL FBSETG (itype,para(indp),npar,stretch,beta,his1(nstrn+1),
cc   &               his2(nstrn+1),am,plas,ifail,sigv,val,
cc   &               detff,beta_detff,xstart,nstart,nsub)
         stop '**** fbset:  fbsetg not activated'
      else  if (itype .lt. 50)  then
cc      CALL FBSETC (itype,para(indp),npar,stretch,beta,his1,
cc   &               his2,am,ifail,sigv,tau,beta,dtimeh,treps,epsv,val,
cc   &               xstart,nstart)
        stop '**** fbset:  fbsetc not activated'
      else  if (itype .lt. 60)  then
cc      CALL FBSETM (itype,para(indp),npar,stretch,beta,his1(nstrn+1),
cc   &               his2(nstrn+1),am,plas,ifail,sigv,val,
cc   &               detff,beta_detff,xstart,nstart,nsub)
         stop '**** fbset:  fbsetm not activated'
cc      CALL FBSETE (itype,para(indp),npar,stretch,beta,his1(nstrn+1),
cc   &               his2(nstrn+1),am,plas,ifail,sigv,val,yield,
cc   &               detff,beta_detff,xstart,nstart,nsub)
         stop '**** fbset:  fbsete not activated'
      else  if (itype .lt. 70)  then
cc      CALL FBSETP (itype,para(indp),npar,stretch,beta,his1(nstrn+1),
cc   &               his2(nstrn+1),am,plas,ifail,sigv,val,yield,
cc   &               detff,beta_detff,xstart,nstart,nsub)
        stop '**** fbset:  fbsetp not activated'
      else  if (itype .lt. 80)  then
        nhisa = nhis-nstrn
cc      CALL FBSETA (itype,para(indp),npar,stretch,beta,his1(nstrn+1),nhisa,
cc   &               his2(nstrn+1),am,plas,ifail,sigv,val,yield,
cc   &               detff,beta_detff,xstart,nstart,nsub,
cc   &               dtime,temp,tempn)
        stop '**** fbset:  fbseta not activated'
      else  if (itype .lt. 90)  then
        nhisa = nhis-nstrn
cc      CALL FBSETU (itype,para(indp),npar,stretch,beta,his1(nstrn+1),nhisa,
cc   &               his2(nstrn+1),am,plas,ifail,sigv,val,yield,
cc   &               detff,beta_detff,xstart,nstart,nsub,
cc   &               dtime,temp,tempn)
        stop '**** fbset:  fbsetu not activated'
c...Shaban
      else  if (itype .lt. 100)  then
        nhisa = nhis-nstrn
cc      CALL FBSETT (itype,para(indp),npar,stretch,beta,his1(nstrn+1),nhisa,
cc   &               his2(nstrn+1),am,plas,ifail,sigv,val,yield,
cc   &               detff,beta_detff,xstart,nstart,nsub,
cc   &               dtime,temp,tempn)
        stop '**** fbset:  fbsett not activated'
      else  if (itype .lt. 110)  then
c--------------------------------------------------------
c....Trip model (Schneidt)
c--------------------------------------------------------
cc 43   continue
        CALL FBTRIP (jsw,imate,incr,isym,nhis,nhis3,iptyp,
     &               nstrn,nq,npvpf5,tpvpf,
     &               para(indp),npar,eps,epsn,
     &               his1,his2,plotv,nplotv,
     &               beta,am,ifail,dtime,temp,tempn,
cc   &               beta,am,ifail,dtime,tempn,tempx,
     &               npar_act,kpar,his3,dksig,dk_eps,dk_epsn)
cc     stop'**** fbset: fbtrip  not active'
cc      return

      else  if (itype .lt. 120)  then
c--------------------------------------------------------
c....Kink Polymer
c--------------------------------------------------------
cc 47   continue
        iffn = 1
        CALL FBKINK (jsw,imate,incr,isym,nhis,nhis3,iptyp,
     &               nstrn,nq,npvpf5,tpvpf,
     &               para(indp),npar,eps,epsn,
     &               his1,his2,plotv,nplotv,
     &               beta,am,ifail,dtime,timef,temp,tempn,
cc   &               beta,am,ifail,dtime,timef,tempn,tempx,
     &               npar_act,kpar,his3,dksig,dk_eps,dk_epsn,
     &               energy, imix, sigvol, xc, 
     &               dksigvol, verbsgp, ndm, lpv,ffn,iffn)
cc     stop'**** fbset: fbkink  not active'
cc      return


      else  if (itype .lt. 130)  then
c--------------------------------------------------------
c....prepreg
c--------------------------------------------------------
        CALL FBPREV (jsw,imate,incr,isym,nhis,nhis3,iptyp,
     &               nstrn,nq,npvpf5,tpvpf,
     &               para(indp),npar,eps,epsn,
     &               his1,his2,plotv,nplotv,
     &               beta,am,ifail,dtime,temp,tempn,strsp,
cc   &               beta,am,ifail,dtime,tempn,tempx,
     &               npar_act,kpar,his3,dksig,dk_eps,dk_epsn)
cc     stop'**** fbset: fbprev   not active'
cc      return

      else  if (itype .lt. 140)  then
c--------------------------------------------------------
c....glassy polymer, anisotropy
c--------------------------------------------------------
        CALL FBANEV (jsw,imate,incr,isym,nhis,nhis3,iptyp,
     &               nstrn,nq,npvpf5,tpvpf,
     &               para(indp),npar,eps,epsn,
     &               his1,his2,plotv,nplotv,
     &               beta,am,ifail,dtime,timef,temp,tempn,
cc   &               beta,am,ifail,dtime,tempn,tempx,
     &               npar_act,kpar,his3,dksig,dk_eps,dk_epsn)
cc     stop'**** fbset: fbanev   not active'
cc      return
      else  if (itype .lt. 150)  then
c--------------------------------------------------------
c....Kink Polymer, anisotropic and micromorph
c--------------------------------------------------------
cc 47   continue
        iffn = 1
        CALL FBKINA (jsw,imate,incr,isym,nhis,nhis3,iptyp,
     &               nstrn,nq,npvpf5,tpvpf,
     &               para(indp),npar,eps,epsn,
     &               his1,his2,plotv,nplotv,
     &               beta,am,ifail,dtime,timef,temp,tempn,
cc   &               beta,am,ifail,dtime,timef,tempn,tempx,
     &               npar_act,kpar,his3,dksig,dk_eps,dk_epsn,
     &               energy, imix, sigvol, xc,
     &               dksigvol, verbsgp, ndm, lpv,ffn,iffn, 
     &               fmic2 ,ct21_ea, ct32_ea,  nmicf)  ! Micro-morph, April 2020
cc     stop'**** fbset: fbkina  not active'
cc      return
      else  if (itype .lt. 160)  then
c--------------------------------------------------------
c....Kink Polymer, with gradient  damage
c--------------------------------------------------------
cc 47   continue
        iffn = 1
        CALL FBKINAD (jsw,imate,incr,isym,nhis,nhis3,iptyp,
     &               nstrn,nq,npvpf5,tpvpf,
     &               para(indp),npar,eps,epsn,
     &               his1,his2,plotv,nplotv,
     &               beta,am,ifail,dtime,timef,temp,tempn,
cc   &               beta,am,ifail,dtime,timef,tempn,tempx,
     &               npar_act,kpar,his3,dksig,dk_eps,dk_epsn,
     &               energy, imix, sigvol, xc,
     &               dksigvol, verbsgp, ndm, lpv,ffn,iffn,
     &               fmic2 ,ct21_ea, ct32_ea,  nmicf)  ! gradient damage, hamdoun 2023
cc     stop'**** fbset: fbkinad  not active'
cc      return
      else  if (itype .lt. 170)  then
c--------------------------------------------------------
c....Kink Polymer, with phase field crazing damage
c--------------------------------------------------------
cc 47   continue
        iffn = 1
        CALL FBCRAZ (jsw,imate,incr,isym,nhis,nhis3,iptyp,
     &               nstrn,nq,npvpf5,tpvpf,
     &               para(indp),npar,eps,epsn,
     &               his1,his2,plotv,nplotv,
     &               beta,am,ifail,dtime,timef,temp,tempn,
cc   &               beta,am,ifail,dtime,timef,tempn,tempx,
     &               npar_act,kpar,his3,dksig,dk_eps,dk_epsn,
     &               energy, imix, sigvol, xc,
     &               dksigvol, verbsgp, ndm, lpv,ffn,iffn,
     &               fmic2 ,ct21_ea, ct32_ea,  nmicf)  ! phase field, hamdoun 2025
cc     stop'**** fbset: fbcraz  not active'
cc      return



      else
            stop '**** fbset: itype .gt. 50'
      endif


cc     if (nsub .eq. 1  .and. isub .eq. 1)   ifail = 1
cc     if (nsub .eq. 2  .and. isub .eq. 2)   ifail = 1
cc     if (nsub .eq. 4  .and. isub .eq. 4)   ifail = 1
cc     if (nsub .eq. 8  .and. isub .eq. 8)   ifail = 1
cc     if (nsub .eq. 16 .and. isub .eq. 16)  ifail = 1

         if (ifail .gt. 0)   goto 155
  154    continue
         if (ifail .eq. 0)   goto 156
         if (ltes .gt. 0)
     &      write(jfile,fmt='(''**** fbset_ite: itrial = '',i4)')itrial
  155  continue
c......No convergence after itrial = ntrial
        write(jfile,fmt='(''**** fbset_ite: no convergence'')')
        if (jfile .ne. 6)
     &   write(6,fmt='(''**** fbset_ite: no convergence, res = '')')
                 ifail = 1
cc               return
c................stop '**** fbset_ite: no convergence'
  156  continue

      if (ifail .gt. 0)   return

      if (ff(1,1) .ge. 1.6 ) then 
          ifail = ifail 
      endif

c....Stresses and tangent

      CALL FBSET_EIGPROJ (beta ,sig ,am ,cm ,nstrn,
     &                    projP ,projL , 
     &            fmic2, ct21h, ct21_ea, ct32h, ct32_ea, nmicf)  ! Micro-morph, April 2020	 


      return
      end

      SUBROUTINE FBSET_EIGPROJ (hill,sig,am,cm,nstrn,
     &                 projP,projL, 
     &               fmic2, ct21h, ct21_ea,ct32h, ct32_ea,nmicf)  ! Micro-morph, April 2020	 
c***********************************************************************
c     derivative of Tensor given in Eigenbasis
c***********************************************************************
      implicit double precision (a-h,o-z)
      common /kiofile/ ifile,jfile
      dimension projP(nstrn,nstrn),projL(nstrn,nstrn,nstrn)
      dimension hill(nstrn), sig(nstrn),
     &          am(nstrn,nstrn), cm(nstrn,nstrn),
     &          fmic2(*), 
     &          ct21h(nmicf,nstrn), ct21_ea(nmicf,nstrn),  ! Micro-morph, April 2020	 
     &          ct32h(nmicf,nstrn), ct32_ea(nmicf,nstrn)  ! Micro-morph, April 2020	 

      dimension xh(6), xNba(6,6), Ki(6,7),
     &          xlam(2),am2(6,6), cm2(6,6)
      data d00,d05,d1,d2,d3/0.d0,0.5d0,1.d0,2.d0,3.d0/

      istrain = 3
      itype = 1

c..2.PK Stresses


      CALL FBSET_PZEROD (sig,nstrn)

c..Note: projP = P, projL = L
      do ij = 1,nstrn
        sig(ij) = 0.d0
        do kl = 1,nstrn
           sig(ij) = sig(ij) + hill(kl)*projP(kl,ij)
        enddo
        do kl = 4,nstrn
           sig(ij) = sig(ij) + hill(kl)*projP(kl,ij)
        enddo
      enddo


      if (nmicf .gt. 0) then       ! Micro-morph mit SET
        CALL FBSET_PZEROD (ct21h,nstrn*nmicf)
        do im = 1,nmicf
        do ij = 1,nstrn
          ct21h(im,ij) = 0.d0
          do kl = 1,nstrn
             ct21h(im,ij) = ct21h(im,ij) + ct21_ea(im,kl)*projP(kl,ij)
          enddo
          do kl = 4,nstrn
             ct21h(im,ij) = ct21h(im,ij) + ct21_ea(im,kl)*projP(kl,ij)
          enddo
        enddo
        enddo

        CALL FBSET_PZEROD (ct32h,nstrn*nmicf)
        do im = 1,nmicf
        do ij = 1,nstrn
          ct32h(im,ij) = 0.d0
          do kl = 1,nstrn
             ct32h(im,ij) = ct32h(im,ij) + ct32_ea(im,kl)*projP(kl,ij)
          enddo
          do kl = 4,nstrn
             ct32h(im,ij) = ct32h(im,ij) + ct32_ea(im,kl)*projP(kl,ij)
          enddo
        enddo
        enddo


      endif


c...Material Tangent

      CALL FBSET_PZEROD (cm,nstrn*nstrn)

      do i = 1,nstrn
      do j = 1,nstrn
      do k = 1,nstrn
      do l = 1,nstrn
           fact = 1.d0
           if (k .ge. 4  .or. l.ge. 4)  then
                    fact = 2.d0
                if (k .ge. 4  .and. l.ge. 4)  then
                    fact = 4.d0
                endif
           endif
           cm(i,j) = cm(i,j) + fact*projP(i,k)*am(k,l)*projP(l,j)
      enddo
      enddo
      enddo
      enddo


      do kl = 1,nstrn
      do mn = 1,nstrn
      do ij = 1,nstrn
         cm(kl,mn) = cm(kl,mn) + hill(ij)*projL(ij,kl,mn)
      enddo

      do ij = 4,nstrn
         cm(kl,mn) = cm(kl,mn) + hill(ij)*projL(ij,kl,mn)
      enddo

      enddo
      enddo

ccc   do i = 1,nstrn
ccc   do j = 1,nstrn
ccc        Tang(i,j) = Tang(i,j) - cm(i,j)
ccc   enddo
cc   enddo


      return
      end


c---------------------------------------------------------------------!
      SUBROUTINE FBSET_SPEC3D(v,d,rot)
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
       IF(sm.EQ.z0_1) RETURN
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
      END  !  SUBROUTINE SPEC3D
c----------------------------------------------------------------------!



c***********************************************************************
      SUBROUTINE FBSET_TR(princ,vec,bas,nstrn)
c***********************************************************************
c     Transforms vector from principle axes to tensor basis
c***********************************************************************
      implicit double precision (a-h,o-z)
      dimension princ(3),bas(nstrn,6),vec(nstrn)

      if (nstrn .eq. 4) then
          vec(1) = princ(1)*bas(1,1) + princ(2)*bas(1,2)
          vec(2) = princ(1)*bas(2,1) + princ(2)*bas(2,2)
          vec(3) = princ(3)*bas(3,3)
          vec(4) = princ(1)*bas(4,1) + princ(2)*bas(4,2)
      else
         CALL FBSET_PZEROD(vec,nstrn)
         do 114 i = 1,nstrn
         do 114 ia = 1,3
 114     vec(i) = vec(i)+princ(ia)*bas(i,ia)
      endif

      return
      end

c***********************************************************************
      SUBROUTINE FBSET_TAN(am,beta,bt,bas,eigval,cm,dgm,nstrn)
c***********************************************************************
c     Tangent modulus
c***********************************************************************
      implicit double precision (a-h,o-z)
      dimension beta(3),bas(nstrn,3),am(3,3),cm(nstrn,nstrn),bt(nstrn),
     &          eigval(3),dgm(nstrn,nstrn,3)
      dimension indbas(3)
      data d00,d1,d2/0.d0,1.d0,2.d0/
      data indbas/1,2,4/

      CALL FBSET_PZEROD(cm,nstrn*nstrn)
      betan = d00
      do 18 i = 1,3
      betan = betan + beta(i)*beta(i)
 18   continue
      betan = dsqrt(betan)

      if (betan .lt. 1.e-14)   then
          do 17 i = 1,3
          do 17 j = 1,3
          cm(i,j) = am(i,j)
 17       continue
      else

      if (nstrn .eq. 4)  then
          ng = 3
          na = 2
      else
          ng = 6
          na = 3
      endif

C---------------------------------------------------------
C... Note: Only upper triangle of dgm is calculated
C....Term 2:

      do 30 ia =  1,na
      do 30 ih =  1,ng
      do 30 jh = ih,ng
      if (nstrn .eq. 4)   then
          i = indbas(ih)
          j = indbas(jh)
      else
          i = ih
          j = jh
      endif
cc      i = ih
cc      j = jh
      cm(i,j) = cm(i,j) + d2*beta(ia)*dgm(i,j,ia)
  30  continue
      if (nstrn .eq. 4)   then
ccc       cm(3,3) = cm(3,3) + d2*beta(3)*dgm(3,3, 3)
      endif
      endif

      CALL FBSET_SYM (cm,nstrn)
C---------------------------

C...Term 1:

      do 10 ih = 1,nstrn
ccc   do 10 jh = ih,nstrn
      do 10 jh = 1,nstrn
      do 10 ia = 1,3
      do 10 ib = 1,3
cc    i = indbas(ih)
cc    j = indbas(jh)
      i = ih
      j = jh
      cm(i,j) = cm(i,j) + am(ia,ib)*bas(i,ia)*bas(j,ib)
  10  continue

cc    cm(3,3) = cm(3,3) + am( 3, 3)*bas(3, 3)*bas(3, 3)


c.....Avoid zero dividence for factorization  !!!
      do 35 i = 1,nstrn
cc    if (dabs(cm(i,i)) .le. 1.d-12)  then
      if ((cm(i,i)) .le. 1.d-12)  then
cc        cm(i,i) = max(d1,dabs(cm(i,i)))
ccccc     cm(i,i) = d1
      endif
  35  continue
cc      if (nstrn. eq. 6)  then
cc          if (cm(5,5) .le. 0.d0)   cm(5,5) = max(d1,cm(5,5))
cc          if (cm(6,6) .le. 0.d0)   cm(6,6) = max(d1,cm(6,6))
cc      endif

cccc  if (isym .eq. 0)
cccc  CALL FBSYM (cm,nstrn)

      return
      end


c***********************************************************************
      SUBROUTINE FBSET_IN (nr,imate,para,nhis,incr,nhis3,iptyp,nq,
     &                     npar,indp)
c***********************************************************************
c     prepare for feap-routine
c***********************************************************************
      implicit double precision (a-h,o-z)
      common /kiofile/ ifile,jfile
      common /setnpar/ nparset
      dimension para(*)

      nq = 1
      indp = 1
      if (nr .eq. 1)   then
        read (ifile,*) itype, xm
      else 
        itype = int(para(1)) 
        npar  = nparset
      endif

c....von Mises fin. def. plasticity
      if (itype .lt. 10 )   then
           CALL FBMIS_IN (nr,imate,para(indp),nparj,nhis,incr,nhis3,
     &                    iptyp,isym)
           nhis3 = nhis3 + 3
c....von Mises fin. def. plasticity with Lemaitre Damage
c.....only deviatoric damage
      else if (itype .lt. 20)   then
cc          CALL FBSETL_IN(nr,imate,para(indp),nhis,incr,nhis3,iptyp,nq)
c....von Mises fin. def. plasticity with  Lemaitre Damage
c..... volumetric  and deviatoric damage
      else if (itype .lt. 30)   then
cc         CALL FBSETV_IN (nr,imate,para(indp),nhis,incr,nhis3,iptyp,
c    &                    nq,nparj)
        stop '**** fbset:  fbsetv not activated'
c....Gurson Model
      else if (itype .lt. 40)   then
cc         CALL FBGURS_IN (nr,imate,para(indp),nparj,nhis,incr,nhis3,iptyp,
cc   &                     isym,nq)
         stop '**** fbset:  fbgurs not activated'
c....Cristescu/Hunsche
      else if (itype .lt. 50)   then
cc          CALL FBCRIS_IN (nr,imate,para(indp),nhis,incr,nhis3,iptyp,nparj)
         stop '**** fbset:  fbcris not activated'
c....Modified Gurson Model (not active anymore)
cc    else if (itype .lt. 60)   then
cc         CALL FBGURM_IN (nr,imate,para(indp),nparj,nhis,incr,nhis3,iptyp,
cc   &                     isym,nq)
         stop '**** fbset:  fbgurs not activated'
c....Greens ellipsoid
      else if (itype .lt. 60)   then
cc       CALL FBGREE_IN (nr,imate,para(indp),nparj,nhis,incr,nhis3,iptyp,
cc   &                   isym,nq)
         stop '**** fbset:  fbgree not activated'
c....(i,j)-class porous model with damage
      else if (itype .lt. 70)   then
cc         CALL FBPORD_IN (nr,imate,para(indp),nparj,nhis,incr,nhis3,iptyp,
cc   &                     isym,nq)
         stop '**** fbset:  fbpord not activated'
c....asymmetric creep
      else if (itype .lt. 80)   then
cc         CALL KCRCA_IN (nr,imate,para(indp),nparj,nhis,incr,nhis3,iptyp,
cc   &                     isym,nq)
         stop '**** fbset:  fbcrca not activated'
c....glue
      else if (itype .lt. 90)   then
         CALL KGLUE_IN (nr,imate,para(indp),nparj,nhis,incr,nhis3,iptyp,
     &                     isym,nq)
cc       stop '**** fbset:  fbglue not activated'
c....kumvte (shaban)
      else if (itype .lt. 100)   then
cc         CALL KUMVTE_IN (nr,imate,para(indp),nparj,nhis,incr,nhis3,iptyp,
cc   &                     isym)
         stop '**** fbset:  kumvte not activated'
c....ktrip  (schneidt)
      else if (itype .lt. 110)   then
         CALL FBTRIP_IN (nr,imate,para(indp),nparj,nhis,incr,nhis3,iptyp,
     &                     isym)
cc       stop '**** fbset:  fbtrip not activated'
c....fbkink  (Poly)
      else if (itype .lt. 120)   then
         CALL FBKINK_IN (nr,imate,para(indp),nparj,nhis,incr,nhis3,
     &                  iptyp,isym,nq)
cc       stop '**** fbset:  fbpoly not activated'
c....fbprev   (prepreg with viscoelasticyty )
      else if (itype .lt. 130)   then
         CALL FBPREV_IN (nr,imate,para(indp),nparj,nhis,incr,nhis3,
     &                   iptyp,isym,nq)
cc       stop '**** fbset:  fbprev  not activated'
c....evolution of anisotropy for glassy polymers (dammann)
      else if (itype .lt. 140 )   then
           CALL FBANEV_IN(nr,imate,para(indp),nparj,nhis,incr,nhis3,
     &                     iptyp,isym,nq)
c....fbkina  (Poly, anisotropy)
      else if (itype .lt. 150)   then
         CALL FBKINA_IN (nr,imate,para(indp),nparj,nhis,incr,nhis3,
     &                  iptyp,isym,nq)
cc       stop '**** fbset:  fbkina not activated'
c....fbkina  (Poly, anisotropy,damage)
      else if (itype .lt. 160)   then
         CALL FBKINAD_IN (nr,imate,para(indp),nparj,nhis,incr,nhis3,
     &                  iptyp,isym,nq)
cc       stop '**** fbset:  fbkinad not activated'
      else if (itype .lt. 170)   then
         CALL FBCRAZ_IN (nr,imate,para(indp),nparj,nhis,incr,nhis3,
     &                  iptyp,isym,nq)
cc       stop '**** fbset:  fbcraz not activated'
      else
         write(jfile,fmt='(''**** fbset_in: itype = '',i4,
     &                     '' wrong'')') itype
         stop'**** fbset_in: itype is wrong'
      endif

      incr = 1   !! fuer ntrial notwendig


      if (nr .eq. 1)   then
c..Set-hill parameter  
        para(1) = itype
        npar    = nparj + 1
        nparset = npar
        para(nparset) = xm 
        write(jfile,1000) xm, npar
 1000    format(5x,'FBSET: Further data',/
     &   7x,'xm .........................................',g12.5,/,
     &   7x,'npar .......................................',i4)
      endif

      return
      end


c***********************************************************************
      SUBROUTINE FBSET_PP(npvpf5,tpvpf,iptyp,itype)
c***********************************************************************
c     prepare for plot variables
c***********************************************************************
      implicit double precision (a-h,o-z)
      character*10 tpvpf(*)

      if (itype .lt.  10)  then
         CALL FBMIS_PP(npvpf5,tpvpf,iptyp)
      else if (itype .lt.  20)  then
cc      CALL FBSETL_PP(npvpf5,tpvpf,iptyp)
      else if (itype .lt.  30)  then
cc       CALL FBSETV_PP(npvpf5,tpvpf,iptyp)
        stop '**** fbset:  fbsetv not activated'
      else if (itype .lt.  40)  then
cc       CALL FBGURS_PP(npvpf5,tpvpf,iptyp)
         stop '**** fbset:  fbgurs not activated'
      else if (itype .lt.  50)  then
cc       CALL FBCRIS_PP(npvpf5,tpvpf,iptyp)
         stop '**** fbset:  fbcris not activated'
      else if (itype .lt.  60)  then
cc       CALL FBGURM_PP(npvpf5,tpvpf,iptyp)
cc       CALL FBGREE_PP(npvpf5,tpvpf,iptyp)
cc       stop '**** fbset:  fbgree not activated'
      else if (itype .lt.  70)  then
cc       CALL FBPORD_PP(npvpf5,tpvpf,iptyp)
      else if (itype .lt.  80)  then
         idam = 1
cc       CALL KCRCA_PP(npvpf5,tpvpf,iptyp,idam)
      else if (itype .lt.  90)  then
cc       CALL KGLUE_PP(npvpf5,tpvpf,iptyp)
      else if (itype .lt.  100)  then
cc       CALL KUMVTE_PP(npvpf5,tpvpf,iptyp)
      else if (itype .lt.  110)  then
         CALL FBTRIP_PP(npvpf5,tpvpf,iptyp)
      else if (itype .lt.  120)  then
         CALL FBKINK_PP(npvpf5,tpvpf,iptyp)
      else if (itype .lt.  130)  then
         CALL FBPREV_PP(npvpf5,tpvpf,iptyp)
      else if (itype .lt.  140)  then
         CALL FBANEV_PP(npvpf5,tpvpf,iptyp)
      else if (itype .lt.  150)  then
         CALL FBKINA_PP(npvpf5,tpvpf,iptyp)
      else if (itype .lt.  160)  then
         CALL FBKINAD_PP(npvpf5,tpvpf,iptyp)
      else if (itype .lt.  170)  then
         CALL FBCRAZ_PP(npvpf5,tpvpf,iptyp)
      else
         stop '**** fbset_pp: itype is wrong'
      endif

      return
      end


c***********************************************************************
      FUNCTION FBSET_NORM(a,nstrn,facd)
c***********************************************************************
c     calcutates norm of deviatoric tensor a
c***********************************************************************
      implicit double precision (a-h,o-z)
      double precision fbset_norm,  fbset_dot
      dimension a(nstrn)

      if (nstrn .eq. 1) then
          fbset_norm = a(1)*(1.d0 - facd)*sqrt(2.d0/3.d0)
      else
          fbset_norm = sqrt(fbset_dot(a,a,nstrn))
      endif

      return
      end

c***********************************************************************
      FUNCTION FBSET_DOT(a,b,nstrn)
c***********************************************************************
c     calcutates inner product of a and b tensors
c***********************************************************************
      implicit double precision (a-h,o-z)
      double precision fbset_norm,  fbset_dot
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

      fbset_dot = sum

      return
      end


C***********************************************************************
      SUBROUTINE FBSET_COP001(a,m,n,r)
C***********************************************************************
C     PROGRAMMBESCHREIBUNG:
C     R(M,N) = A(M,N)
C
C     PARAMETER:
C
C     A      (E)    MATRIX MIT M ZEILEN UND N SPALTEN
C     M      (E)    ANZAHL DER ZEILEN
C     N      (E)    ANZAHL DER SPALTEN
C     R      (A)    MATRIX MIT M ZEILEN UND N SPALTEN
C
C***********************************************************************
      IMPLICIT DOUBLE PRECISION (A-H,O-Z)
      DIMENSION A(M*N),R(M*N)
      MN =M*N
      DO 1 I=1,MN
    1 R(I)=A(I)
      RETURN
      END

c ----------------------------------------------------------------------
c
      SUBROUTINE FBSET_PZEROD(v,nn)
c.... zero real*8 array
c
      real*8 v(nn)
      do 100 n = 1,nn
100   v(n) = 0.0
      return
      end

c ----------------------------------------------------------------------
c
      SUBROUTINE FBSET_C3INV (c,c1,detf,icheck,nr)
c
c....inverse of 2x2 or 3x3 matrix
c....Fuer icheck > 0 wird ein Check ausgefuhrt
c
      double precision c(3,3),c1(3,3),detf
c
c....2-d
      if (nr .eq .4)   then
         detf=c(1,1)*c(2,2)-c(1,2)*c(2,1)
         if (icheck .gt. 0 .and. detf .le. 0.0d0)  return
         if (icheck .ne. 0)  icheck = 0
c
         c1(1,1)= c(2,2)/detf
         c1(2,1)=-c(2,1)/detf
         c1(3,1)= 0.d0
         c1(1,2)=-c(1,2)/detf
         c1(2,2)= c(1,1)/detf
         c1(3,2)= 0.d0
         c1(1,3)= 0.d0
         c1(2,3)= 0.d0
         c1(3,3)= 1.d0/c(3,3)
         detf = detf*c(3,3)
c
c...3-d
      else if (nr .eq. 6)   then
         detf = c(1,1)*c(2,2)*c(3,3)+c(1,2)*c(2,3)*c(3,1)+
     &          c(1,3)*c(2,1)*c(3,2)-c(3,1)*c(2,2)*c(1,3)-
     &          c(3,2)*c(2,3)*c(1,1)-c(3,3)*c(2,1)*c(1,2)
         if (icheck .gt. 0 .and. detf .le. 0.0d0)  return
         if (icheck .ne. 0)  icheck = 0
c
         c1(1,1)= (c(2,2)*c(3,3)-c(3,2)*c(2,3))/detf
         c1(2,2)= (c(1,1)*c(3,3)-c(3,1)*c(1,3))/detf
         c1(3,3)= (c(1,1)*c(2,2)-c(2,1)*c(1,2))/detf
c
ccc...   c1(3,1)= (c(1,1)*c(3,2)-c(3,1)*c(1,2))/detf <---Fehler Bengt
ccc
         c1(2,1)=-(c(2,1)*c(3,3)-c(3,1)*c(2,3))/detf
         c1(3,1)= (c(2,1)*c(3,2)-c(2,2)*c(3,1))/detf
         c1(3,2)=-(c(1,1)*c(3,2)-c(3,1)*c(1,2))/detf
c
         c1(1,2)=-(c(1,2)*c(3,3)-c(3,2)*c(1,3))/detf
         c1(1,3)= (c(1,2)*c(2,3)-c(2,2)*c(1,3))/detf
         c1(2,3)=-(c(1,1)*c(2,3)-c(2,1)*c(1,3))/detf

      else
           stop'****c3inv: ndim is wrong'
      endif
c
      return
      end

c **********************************************************************
      SUBROUTINE FBSET_SYM(a,na)
c....Symmetrisieren einer na*na Matrix
      implicit double precision (a-h,o-z)
      dimension a(na,na)
c
      do 100 i = 1,na
      do 100 j = 1,i
      a(i,j) = a(j,i)
100   continue
      return
      end

      SUBROUTINE FBSET_EIGPROJ2 (bas,eigval,nstrn,icase,ea,da,fa,
     &                           dedlam,dedlamdlam,projP,projL,yn)
c***********************************************************************
c     Projection tensors P and L = 
c     first and second derivative of tensor given in Eigenbasis
c     Note: projP  = P (projection tensor for stress and tangent)
c           projL = L (projection tensor for tangent)
c***********************************************************************
      implicit double precision (a-h,o-z)
      common /kiofile/ ifile,jfile
      dimension bas(nstrn,6),eigval(3),ea(3),da(3),fa(3),
     &          dedlam(3),dedlamdlam(3),yn(3,3),
     &          projP(nstrn,nstrn),projL(nstrn,nstrn,nstrn),
     &          projPhh(6,6),projLhh(6,6,6),
     &          projPh(3,3,3,3),projLh(3,3,3,3,3,3)
      dimension hvec(6)
      data d00,d05,d1,d2,d3,d4/0.d0,0.5d0,1.d0,2.d0,3.d0,4.d0/

c..projP.....................................................

      CALL FBSET_PZEROD (projP,nstrn*nstrn)

c...Eq. (19) in Miehe/Lambrecht
      do ij = 1,nstrn
      do kl = 1,nstrn
      do ia = 1,3
         projP(ij,kl) = projP(ij,kl) +
     &                  da(ia)*bas(ij,ia)*bas(kl,ia)
      enddo
      enddo
      enddo

      do i = 1,3
      if (i .eq. 1) then
          ia = 1
          ib = 2
          ic = 4
      else if (i.eq. 2)  then
          ia = 2
          ib = 3
          ic = 5
      else if (i.eq. 3)  then
          ia = 1
          ib = 3
          ic = 6
      endif

c..Two equal eigenvalues
      if (eigval(ia) .eq. eigval(ib) ) then
        thetaab = 0.5d0*da(ia)
      else
        thetaab = (ea(ia) - ea(ib))/(eigval(ia) - eigval(ib))
      endif


      do ij = 1,nstrn
      do kl = 1,nstrn
         projP(ij,kl) = projP(ij,kl) + thetaab*bas(ij,ic)*bas(kl,ic)
      enddo
      enddo
      enddo

c....Test projP

      ltes = 0
      if (ltes .gt. 0) then
       CALL FBSET_PZEROD (projPh,3*3*3*3)

       do i = 1,3
       do j = 1,3
       do k = 1,3
       do l = 1,3
       do ia = 1,3
          projPh(i,j,k,l) = projPh(i,j,k,l) +
     &        dedlam(ia)*yn(i,ia)*yn(j,ia)*yn(k,ia)*yn(l,ia)
       do ib = 1,3
       if (ib .ne. ia) then
         fact = (ea(ia) - ea(ib))/(eigval(ia) - eigval(ib))/2.d0
         projPh(i,j,k,l) = projPh(i,j,k,l) + fact
     &    *yn(i,ia)*yn(j,ib)*(yn(k,ia)*yn(l,ib)+yn(k,ib)*yn(l,ia))
       endif
       enddo
       enddo
       enddo
       enddo
       enddo
       enddo

       do ij = 1,nstrn
         i = ij
         j = ij
         if (ij .eq. 4)  i=1
         if (ij .eq. 4)  j=2
         if (ij .eq. 5)  i=2
         if (ij .eq. 5)  j=3
         if (ij .eq. 6)  i=1
         if (ij .eq. 6)  j=3
       do kl = 1,nstrn
         k = kl
         l = kl
         if (kl .eq. 4)  k=1
         if (kl .eq. 4)  l=2
         if (kl .eq. 5)  k=2
         if (kl .eq. 5)  l=3
         if (kl .eq. 6)  k=1
         if (kl .eq. 6)  l=3
         projPhh(ij,kl) = projP(ij,kl) - projPh(i,j,k,l)
         projP(ij,kl) = projPh(i,j,k,l)
       enddo
       enddo
      endif   ! ende test

c..projPB.....................................................

cc    dedlamdlam(1) = 0.D0
cc    dedlamdlam(2) = 0.D0
cc    dedlamdlam(3) = 0.D0

      CALL FBSET_PZEROD (projL,nstrn*nstrn*nstrn)

      do ij = 1,nstrn
      do kl = 1,nstrn
      do mn = 1,nstrn
      do ia = 1,3
         projL(ij,kl,mn) = projL(ij,kl,mn) +
     &                 fa(ia)*bas(ij,ia)*bas(kl,ia)*bas(mn,ia)
cc   &         dedlamdlam(ia)*bas(ij,ia)*bas(kl,ia)*bas(mn,ia)
      enddo
      enddo
      enddo
      enddo

      do i = 1,6
      if (i .eq. 1) then
          ia = 1
          ib = 2
          ic = 4
      else if (i.eq. 2)  then
          ia = 1
          ib = 3
          ic = 6
      else if (i.eq. 3)  then
          ia = 2
          ib = 1
          ic = 4
      else if (i.eq. 4)  then
          ia = 2
          ib = 3
          ic = 5
      else if (i.eq. 5)  then
          ia = 3
          ib = 1
          ic = 6
      else if (i.eq. 6)  then
          ia = 3
          ib = 2
          ic = 5
      endif


      if (eigval(ia) .eq. eigval(ib) ) then
        thetaab = 0.5d0*da(ia)
        zetaab  = fa(ia)/8.d0
      else
        thetaab = (ea(ia) - ea(ib))/(eigval(ia) - eigval(ib))
        zetaab  = (thetaab - 0.5*da(ib)) /(eigval(ia) - eigval(ib))
      endif


      do ij = 1,nstrn
      do kl = 1,nstrn
      do mn = 1,nstrn
          projL(ij,kl,mn) = projL(ij,kl,mn) + d2*zetaab*
     &      (   bas(ij,ib) * bas(kl,ic)*bas(mn,ic)
     &       +  bas(kl,ib) * bas(mn,ic)*bas(ij,ic)
     &       +  bas(mn,ib) * bas(ij,ic)*bas(kl,ic) )

c...Schreibtest
         if (ij.eq.-1.and.kl.eq.4.and. mn.eq.1 ) then
cc        jfile=6

          delta = (   bas(ij,ib) * bas(kl,ic)*bas(mn,ic)
     &       +  bas(kl,ib) * bas(mn,ic)*bas(ij,ic)
     &       +  bas(mn,ib) * bas(ij,ic)*bas(kl,ic) )


           x1 = projL(ij,kl,mn)
           write(jfile,fmt='(''ij  kl  mn'',6i4)') ij, kl, mn
           write(jfile,fmt='(''ia  ib  ic'',6i4)') ia, ib, ic
           write(jfile,fmt='(''betaab x1'',6e20.6)') betaab, x1
           write(jfile,fmt='('' bas(ij,ib)  bas(kl,ic)  bas(mn,ic)'',
     &                6e20.6)') bas(ij,ib), bas(kl,ic), bas(mn,ic)
           write(jfile,fmt='('' bas(kl,ib)  bas(mn,ic)  bas(ij,ic)'',
     &                6e20.6)') bas(kl,ib), bas(mn,ic), bas(ij,ic)
           write(jfile,fmt='('' bas(mn,ib)  bas(ij,ic)  bas(kl,ic)'',
     &                6e20.6)') bas(mn,ib), bas(ij,ic), bas(kl,ic)
           write(jfile,fmt='(''delta '',6e20.6)')delta
         endif

      enddo
      enddo
      enddo
      enddo


ccc   CALL FBSET_PZEROD (projL,nstrn*nstrn*nstrn)   !! test


      ival = 3
      tol = 1.d-12
      if ( abs(eigval(1)-eigval(2)) .lt. tol) then
        ival = 2
        ia = 1
        ib = 2
        ic = 3
      else if ( abs(eigval(2) - eigval(3)) .lt. tol ) then
        ival = 2
        ia = 2
        ib = 3
        ic = 1
      else if ( abs(eigval(1)-eigval(3)) .lt. tol ) then
        ival = 2
        ia = 1
        ib = 3
        ic = 2
      endif


      if (ival .eq. 2) then
        if ( abs(eigval(ia)-eigval(ic)) .lt. tol ) then
cccc         stop '**** fbset_eigprojP: three equal EV '
cc           write(jfile,fmt='('' **** fbset_eigprojP: three equal EV
cc   &                         '')')
             eigval(ic) = eigval(ic) * 1.0000001d0
        endif
        thetaab = 0.5d0*da(ia)
        thetaca = (ea(ic) - ea(ia))/(eigval(ic) - eigval(ia))
        zetaca  = (thetaca - 0.5*da(ia)) /(eigval(ic) - eigval(ia))
        eta = zetaca

      else

        eta = 0.d0
        do ka = 1,3
        do kb = 1,3
        do kc = 1,3
        if (kb .ne. ka) then
        if (kc .ne. ka .and. kc .ne. kb)  then
           eta = eta + ea(ka)/(d2*(eigval(ka)-eigval(kb))
     &                         *(eigval(ka)-eigval(kc)))
        endif
        endif
        enddo
        enddo
        enddo
      endif


cc   eta = 0.d0

      do i = 1,3
      if (i .eq. 1) then
          ja = 1
          jb = 2
          jc = 3
          ia = 4
          ib = 6
          ic = 5
      else if (i.eq. 2)  then
          ja = 1
          jb = 3
          jc = 2
          ia = 6
          ib = 4
          ic = 5
      else if (i.eq. 3)  then
          ja = 2
          jb = 3
          jc = 1
          ia = 5
          ib = 4
          ic = 6
      endif

      do ij = 1,nstrn
      do kl = 1,nstrn
      do mn = 1,nstrn
         projL(ij,kl,mn) = projL(ij,kl,mn) + eta*
     &     bas(ij,ia) * (bas(kl,ib)*bas(mn,ic)+bas(kl,ic)*bas(mn,ib))
      enddo
      enddo
      enddo
      enddo

c....Test projL

      if (ltes .gt. 0) then
       CALL FBSET_PZEROD (projLh,3*3*3*3*3*3)

       do i = 1,3
       do j = 1,3
       do k = 1,3
       do l = 1,3
       do m = 1,3
       do n = 1,3
       do ia = 1,3
         projLh(i,j,k,l,m,n) = projLh(i,j,k,l,m,n) +
     &     d4*dedlamdlam(ia)
     &      * yn(i,ia)*yn(j,ia)*yn(k,ia)*yn(l,ia)*yn(m,ia)*yn(n,ia)
       do ib = 1,3
       if (ib .ne. ia) then
         betaab =  1.d0/(2.d0*(eigval(ib)-eigval(ia)))*
     &      (dedlam(ib)-(ea(ia) - ea(ib))/(eigval(ia) - eigval(ib)))
cc       betaab = 0.d0
         projLh(i,j,k,l,m,n) = projLh(i,j,k,l,m,n) + betaab*
     &        (yn(i,ib)*yn(j,ib)*(yn(k,ia)*yn(l,ib)+yn(k,ib)*yn(l,ia))
     &                          *(yn(m,ia)*yn(n,ib)+yn(m,ib)*yn(n,ia))
     &       + yn(k,ib)*yn(l,ib)*(yn(i,ia)*yn(j,ib)+yn(i,ib)*yn(j,ia))
     &                          *(yn(m,ia)*yn(n,ib)+yn(m,ib)*yn(n,ia))
     &       + yn(m,ib)*yn(n,ib)*(yn(i,ia)*yn(j,ib)+yn(i,ib)*yn(j,ia))
     &                          *(yn(k,ia)*yn(l,ib)+yn(k,ib)*yn(l,ia))
     &        )


         if (i.eq.-1 .and. j.eq.1.and.k.eq.1 .and. l.eq.2.and.
     &       m.eq.1 .and. n.eq.1 ) then

         delta= (yn(i,ib)*yn(j,ib)*(yn(k,ia)*yn(l,ib)+yn(k,ib)*yn(l,ia))
     &                          *(yn(m,ia)*yn(n,ib)+yn(m,ib)*yn(n,ia))
     &       + yn(k,ib)*yn(l,ib)*(yn(i,ia)*yn(j,ib)+yn(i,ib)*yn(j,ia))
     &                          *(yn(m,ia)*yn(n,ib)+yn(m,ib)*yn(n,ia))
     &       + yn(m,ib)*yn(n,ib)*(yn(i,ia)*yn(j,ib)+yn(i,ib)*yn(j,ia))
     &                          *(yn(k,ia)*yn(l,ib)+yn(k,ib)*yn(l,ia))
     &        )

           x2 = projLh(i,j,k,l,m,n)
           write(jfile,fmt='(''i j  k l  m n'',6i4)') i,j, k,l, m,n
           write(jfile,fmt='(''ia  ib   '',6i4)') ia, ib
           write(jfile,fmt='(''betaab x2'',6e20.6)') betaab , x2

            B11 = yn(i,ib)*yn(j,ib)
            B12 = (yn(k,ia)*yn(l,ib)+yn(k,ib)*yn(l,ia))
            B13 = (yn(m,ia)*yn(n,ib)+yn(m,ib)*yn(n,ia))
            B21 = yn(l,ib)*yn(l,ib)
            B22 = (yn(i,ia)*yn(j,ib)+yn(i,ib)*yn(j,ia))
            B23 = (yn(m,ia)*yn(n,ib)+yn(m,ib)*yn(n,ia))
            B31 =  yn(m,ib)*yn(n,ib)
            B32 = (yn(i,ia)*yn(j,ib)+yn(i,ib)*yn(j,ia))
            B33 = (yn(k,ia)*yn(l,ib)+yn(k,ib)*yn(l,ia))


           write(jfile,fmt='('' B11   B12   B13 '',
     &                6e20.6)') B11,  B12,  B13
           write(jfile,fmt='('' B21   B22   B23 '',
     &                6e20.6)') B21,  B22,  B23
           write(jfile,fmt='('' B31   B32   B33 '',
     &                6e20.6)') B31,  B32,  B33
           write(jfile,fmt='(''delta '',6e20.6)')delta

         endif

       endif

       enddo
       enddo
       enddo
       enddo
       enddo
       enddo
       enddo
       enddo

cc     CALL FBSET_PZEROD (projLh,3*3*3*3*3*3)

       do i = 1,3
       do j = 1,3
       do k = 1,3
       do l = 1,3
       do m = 1,3
       do n = 1,3
       do ia = 1,3
       do ib = 1,3
       do ic = 1,3
       if (ib .ne. ia) then
       if (ic .ne. ia .and. ic .ne. ib)  then
         gammaab =  ( ea(ia)*(eigval(ib) - eigval(ic))
     &              + ea(ib)*(eigval(ic) - eigval(ia))
     &              + ea(ic)*(eigval(ia) - eigval(ib))
     &             )/(
     &                (eigval(ic)-eigval(ia))*(eigval(ic) - eigval(ib))
     &              * (eigval(ia) - eigval(ib))*4.d0
     &               )
cc       gammaab = 0.d0
         projLh(i,j,k,l,m,n) = projLh(i,j,k,l,m,n) + gammaab*
     &        (yn(i,ia)*yn(j,ib)*(yn(k,ia)*yn(l,ic)+yn(k,ic)*yn(l,ia))
     &                          *(yn(m,ib)*yn(n,ic)+yn(m,ic)*yn(n,ib))
     &       + yn(i,ia)*yn(j,ib)*(yn(k,ib)*yn(l,ic)+yn(k,ic)*yn(l,ib))
     &                          *(yn(m,ia)*yn(n,ic)+yn(m,ic)*yn(n,ia))
     &        )
         if (i.eq.1 .and. j.eq.1.and.k.eq.1 .and. l.eq.1.and.
     &       m.eq.1 .and. n.eq.1 ) then
         x = projLh(i,j,k,l,m,n)
         endif
       endif
       endif
       enddo
       enddo
       enddo
       enddo
       enddo
       enddo
       enddo
       enddo
       enddo


       do ij = 1,nstrn
         i = ij
         j = ij
         if (ij .eq. 4)  i=1
         if (ij .eq. 4)  j=2
         if (ij .eq. 5)  i=2
         if (ij .eq. 5)  j=3
         if (ij .eq. 6)  i=1
         if (ij .eq. 6)  j=3
       do kl = 1,nstrn
         k = kl
         l = kl
         if (kl .eq. 4)  k=1
         if (kl .eq. 4)  l=2
         if (kl .eq. 5)  k=2
         if (kl .eq. 5)  l=3
         if (kl .eq. 6)  k=1
         if (kl .eq. 6)  l=3
       do mn = 1,nstrn
         m = mn
         n = mn
         if (mn .eq. 4)  m=1
         if (mn .eq. 4)  n=2
         if (mn .eq. 5)  m=2
         if (mn .eq. 5)  n=3
         if (mn .eq. 6)  m=1
         if (mn .eq. 6)  n=3
         projLhh(ij,kl,mn) = projL(ij,kl,mn) - projLh(i,j,k,l,m,n)
ccc      projL(ij,kl,mn) = projLh(i,j,k,l,m,n)
       enddo
       enddo
       enddo

      endif      ! ende test

      ia = ia

      return
      end




      SUBROUTINE FBSET_EIGV2(nr,b,bas,eigval,detff,nstrn,icase,yn)
c***********************************************************************
c     Eigenvalues, tensor basis
c***********************************************************************
      implicit double precision (a-h,o-z)
      common /kiofile/ ifile,jfile
      dimension b(nstrn),bas(nstrn,6),eigval(3),eigva2(3)
      dimension hd(6),bb2(6),eins(6),xda(3),
     &          hvec(6), yn(3,3), xah(3), xbh(3), xch(3), xtrm(3),
     &          bash(6,6)
      dimension xmat(3,3), wertr(3), werti(3),
     &          hilf(3),x(3),bh(3)
      INTEGER IHILF(6),EIGEN,BASIS,RES,LOW,HIGH
      logical ldr1, ldr2
      data d00,d05,d1,d2,d3,d4,d9 /0.d0,0.5d0,1.d0,2.d0,3.d0,4.d0,9.d0/
      data eins /1.d0,1.d0,1.d0,0.d0,0.d0,0.d0/
      pi2=dasin(d1)*d4
      pi =dasin(d1)*d2

      xmat(1,1) = b(1)
      xmat(1,2) = b(4)
      xmat(1,3) = b(6)
      xmat(2,1) = b(4)
      xmat(2,2) = b(2)
      xmat(2,3) = b(5)
      xmat(3,1) = b(6)
      xmat(3,2) = b(5)
      xmat(3,3) = b(3)

      n  = 3
      nd = 3
      ldr1 = .false.
      ldr2 = .false.
      deins = 1.d0
      dnull = 0.d0
      iloe  = 0
      kaus  = jfile
      mani  = 0

cc    eps = 1.d-9
cc    do i = 1,3
cc    do j = 1,3
cc       if ( abs(xmat(i,j)) .lt. eps)   xmat(i,j) = eps
cc    enddo
cc    enddo


      CALL FBSET_EI3  (N     ,ND    ,xMAT ,eigval ,WERTI ,
     &                yn     ,HILF  ,IHILF,LDR1  ,LDR2  ,
     &                XLMAX ,XLMIN ,COND ,MANI  ,KAUS  ,
     &                DEINS ,DNULL ,DEPS ,DMAX  ,X     ,
     &                ILOE  ,BH    )

      do i = 1,3
         if(i.eq.1)  then
            ia = 1
            ja = 2
         else if(i.eq.2)  then
            ia = 1
            ja = 3
         else if(i.eq.3)  then
            ia = 2
            ja = 3
         endif
         xbh(i) = yn(1,ia)*yn(1,ja) + yn(2,ia)*yn(2,ja)
     &          + yn(3,ia)*yn(3,ja)
      enddo

      do ia = 1,3
       bas(1,ia) = yn(1,ia)*yn(1,ia)
       bas(2,ia) = yn(2,ia)*yn(2,ia)
       bas(3,ia) = yn(3,ia)*yn(3,ia)
       bas(4,ia) = yn(1,ia)*yn(2,ia)
       bas(5,ia) = yn(2,ia)*yn(3,ia)
       bas(6,ia) = yn(1,ia)*yn(3,ia)
      enddo


      do i = 1,3
       if (i .eq. 1) then
          ia = 1
          ib = 2
       else if (i.eq. 2)  then
          ia = 2
          ib = 3
       else if (i.eq. 3)  then
          ia = 1
          ib = 3
       endif
       ic = 3 + i

       bas(1,ic) = d2*yn(1,ia)*yn(1,ib)
       bas(2,ic) = d2*yn(2,ia)*yn(2,ib)
       bas(3,ic) = d2*yn(3,ia)*yn(3,ib)
       bas(4,ic) = yn(1,ia)*yn(2,ib)+yn(1,ib)*yn(2,ia)
       bas(5,ic) = yn(2,ia)*yn(3,ib)+yn(2,ib)*yn(3,ia)
       bas(6,ic) = yn(1,ia)*yn(3,ib)+yn(1,ib)*yn(3,ia)

      enddo

      ia = ia

      ltes = 0
      if (ltes .gt. 0) then
       CALL FBSET_TR(eigval,hvec,bas,6)
       do i = 1,6
         hvec(i) = hvec(i) - b(i)
       enddo
      endif

      return
      end



C***********************************************************************
C       PROGRAMMIERER:                       MAHNKEN
C       LETZTE AENDERUNG:  16.09.91          MAHNKEN
C***********************************************************************
      SUBROUTINE FBSET_EI3 (N     ,ND    ,MAT  ,WERTR ,WERTI ,
     &                   EIVEC ,HILF  ,IHILF,LDR1  ,LDR2  ,
     &                   XLMAX ,XLMIN ,COND ,MANI  ,KAUS  ,
     &                   DEINS ,DNULL ,DEPS ,DMAX  ,X     ,
     &                   ILOE  ,B     )
C***********************************************************************
C     EIGENWERTANALYSE NACH EINEM PROGRAMM VON
C     ENGELIN/MUELGESS
C
C     ACHTUNG: das Programm liefert keine orthogonalen EVn
C     fuer falls auf Nebendiagonalen Nullelemente sind
C
C     FALLS
C     MANI = 0: KEINE MANIPULATION  VON MAT
C***********************************************************************
      INTEGER IHILF(N),EIGEN,BASIS,RES,LOW,HIGH
      DOUBLE PRECISION MAT(ND,N),WERTR(N) ,WERTI(N),EIVEC(ND,N),
     &                 HILF(N)  ,XLMAX    ,XLMIN ,COND ,sum ,
     &                 ALMIN    ,CMIN     ,WMIN  ,X(N) ,B(N),
     &                 DEINS    ,DNULL    ,DEPS  ,DMAX,
     &                 EIVEC2(3,3), WERTR2(3), WMAX
      DOUBLE PRECISION E(3), K0, EPS
      INTEGER  FAIL
      LOGICAL TRD, ABSCNV, VEC
      LOGICAL LDR1, LDR2
      DATA BASIS/16/

C....AUSGABE DES TESTBEISPIELS
      LTES = 0
      IF (LTES .NE. 0)   THEN
        WRITE(KAUS,2000)
        DO 10 I=1,N
   10   WRITE(KAUS,2010)(MAT(I,J),J=1,N)
      ENDIF

      do i = 1,3
      do j = 1,3
           eivec2(i,j) = mat(i,j)
      enddo
      enddo

c...Routine von Menzel       (25.02.2008)
cc       CALL SPDE3D(v,d,rot)
      CALL FBSET_SPEC3D(eivec2,wertr2,irot)


c...Sortieren nach Groesse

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
       wertr(i) = wertr2(ih)
       do k = 1,3
       eivec(k,i) = eivec2(k,ih)
       enddo
      enddo

C
C***  NORMIERUNG DER EIGENVEKTOREN (RM. 6.11.1991)
C
cc     DO 29 I = 1,N
cc     SUM = 0.0D0
cc     DO 28 K = 1,N
cc  28   SUM = SUM + EIVEC(K,I)*EIVEC(K,I)
cc     SUM = SQRT(SUM)
cc     DO 31 K = 1,N
cc 31   EIVEC(K,I) = EIVEC(K,I)/ SUM
cc 29   CONTINUE

C....AUSGABE DER LOESUNG
       IF (LDR1)   THEN
        WRITE(KAUS,2015)
        WRITE(KAUS,2020)(WERTR(I),WERTI(I),I=1,N)
        WRITE(KAUS,2030)
        DO 20 I=1,N
   20   WRITE(KAUS,2040)(EIVEC(I,J),J=1,N)
C++       STOP 'BERECHNUNG PROGRAMMGEMAESS BEENDET!'
       ENDIF

c***  Test auf orthogonalitaet
      ltes2 = 0

      if (ltes2 .gt. 0)    then
cc    kaus = 4

      do 26 i = 1,n
      do 26 j = i,n
      sum = 0.0
      do 27 k = 1,n
      sum = sum + eivec(k,i)*eivec(k,j)
 27   continue
      write(kaus,1009) i,j, sum
 26   continue
 1009 format(' fbset_EI3: sum(',i3,',',i3,') = ', e16.8)
      endif




      IF (LTES .NE. 0)   THEN
      CALL FBSET_PZEROD (mat,n*n)

C...VERMUTLICH: MAT = Q * D * Q(T)
      DO 33 I = 1,N
      DO 33 J = 1,N
      DO 33 K = 1,N
 33   MAT(J,K) = MAT(J,K) + WERTR(I)*EIVEC(J,I)*EIVEC(K,I)

         WRITE(KAUS,2000)
         DO 32 I=1,N
  32     WRITE(KAUS,2010)(MAT(I,J),J=1,N)
      ENDIF

      RETURN

 2000 FORMAT(14H0TESTBEISPIEL:,/,14(1H=),/,
     &       1X,'ZU BER_ECHNENDE MATRIX:',/)
 2010 FORMAT(6(1X,D12.4))
 2015 FORMAT(/,1X,'-BER_ECHNETE EIGENWERTE:    REALTEIL    I  ',
     &       'IMAGINAERTEIL',/,25X,31(1H-))
 2020 FORMAT(24X,D15.5,' I',D15.5)
 2030 FORMAT(/,1X,'-MATRIX DER NORMALISIERTEN EIGENVEKTOREN:',/)
 2040 FORMAT(6(1X,D12.4))
 1007 FORMAT(' XLMAX = ',1PE12.6,' XLMIN = ',1PE12.6,
     &       ' KOND = ',1PE12.6,//)
 1008 FORMAT(' XLMAX = ',1PE12.6,' KOND =  infty  !! ')
      END





c ----------------------------------------------------------------------
      FUNCTION FBSET_DET33 (cc)
      double precision cc(3,3),fbset_det33
      fbset_det33 = cc(1,1)*cc(2,2)*cc(3,3)+cc(1,2)*cc(2,3)*cc(3,1)+
     &              cc(1,3)*cc(2,1)*cc(3,2)-cc(3,1)*cc(2,2)*cc(1,3)-
     &              cc(3,2)*cc(2,3)*cc(1,1)-cc(3,3)*cc(2,1)*cc(1,2)
      return
      end


