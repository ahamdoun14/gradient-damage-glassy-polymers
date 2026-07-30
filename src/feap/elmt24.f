C**C*DECK ELMT24
C     VERZEICHNIS:        FEAP/ELM
c **********************************************************************
      SUBROUTINE ELMT24(d,ul,xl,ix,tl,s,p,ndf,ndm,nst,isw)
c **********************************************************************
c     Geometrically non-linear brick-element for 3d problems for micromorphic model
c       (c) A.Hamdoun              (Paderborn)         Sep 22, 2021
c **********************************************************************
c     Subroutines:
c     modl24:  stresses and tangent
c     shap24:  shapes
c     geom24:  B-matrices
c     geom24:  Deformation gradient
c     ploa24:  residual
c     smat24:  stiffness matrix
c     cond24:  condensation for enhanced formulation
c     neoh03:  Neo Hookeelastic model
c     ina24:   provide plot variables for INA-SP
c     inp24:   prepare for elmt24
c************************************************************************
c
c....Input data d(1:7)
c
c     d(1) integration order, lricht
c           = 2: eight quadrature points
c           = 3: 16      -"-      -"-
c           = 5: nine    -"-      -"-
c     d(2) element type, ieltyp
c           = 1: 8 node element Q1
c           = 2: not implemented
c           = 3: 8 node element Q1/E4
c     d(3) formulation, ieul
c           = 0: LAGRANGE formulation
c           = 1: EULER formulation
c     d(4) material type, imate ---> fbmatn
c     d(5) type of problem, iptyp
c              : not use here
c     d(6:8) x-,y- and z-load per unit volume
c
c....Input data d(11:*) for material law, see inp24
c
c **********************************************************************

      implicit double precision (a-h,o-z)
      parameter (ndofm =11,nstrh=6,nplotv=30,ndfh=10,ndmh=3)
      parameter (nmicf = 1)  ! Number of micro forces
      INCLUDE 'bdata.inc'
      INCLUDE 'plotf'
      common /cdata/  numnp,numel,nummat,nen,neq,ipr
      common /eldata/ dm,n,ma,mct,iel,nel
      INCLUDE 'iofile.inc'
      common /strnum/ istv
      INCLUDE 'prlod.inc'
      INCLUDE 'hdata.inc'
      INCLUDE 'h.inc'
      save /cdata/,/eldata/,/strnum/
      dimension xl(ndm,*),tl(*),ix(*),d(*),ul(ndf,*),s(nst*nst),p(nst)
      dimension xj0(ndfh,ndfh),ss(9),tt(9),rr(9),wg(9),
     &          ff(3,3),ffn(3,3),
     &          dmat(nstrh*nstrh) ,sig(nstrh),shp(ndmh+1,12),
     &          b(nstrh*ndfh*ndofm),iadr(10),
     &          pt(ndfh*ndofm),smt(ndfh*ndofm*ndfh*ndofm),plotv(nplotv),
     &          xu(ndfh*ndmh),xun(ndfh*ndmh),xunn(ndfh*ndmh),
     &          coordgp(3),volforc(3),sigmat(3,3), timef(2), 
     &          energy(10)
      dimension ndfv(5),nstrv(3),nnodv(5),indp(5),partem(10),   
     &          var(ndfh),varn(ndfh), uln(ndfh*2*24), verbskn(1000),
     &          fmic2(nmicf+4),ct21(nmicf*nstrh),ct32(nmicf*nstrh),
     &          ct41(3,3), lrih(2), lint(2), gradev(ndmh),smic(3)


c....goto correct array processor
      goto (1,2,3,4,5,3,7,4), isw

c----------------------------------------------------------------
c....isw=1: input element data and material properties
c----------------------------------------------------------------

   1  continue
      CALL INP24 (1,d,imate,lrih,ieltyp,ss,tt,rr,wg,incr,ndofl,
     &  nh1,nh2,iadr,nhis,plotv,nplotv,ndf,lint,ieul,nenh,iptyp,nhis3,
     &  nstr,nstrn,ifail,nq,nh4,lsnmtg,npar, 
     &  ndfv,nstrv,nnodv,ndm,ndfg,nst,indp,partem,icoup,nhisT,nhisM,
     &  ng)
      return

   2  return

c----------------------------------------------------------------
c....isw=3: compute residual and element matrices
c----------------------------------------------------------------

   3  continue

c....Vorleaufig
      temp = 20.d0
      tempn = 20.d0

      tempn = tempkn(1)   ! am 17.04.08 wieder zuruckgesetz wegen ina
      temp  = tempk(1)


      dtime    = a(1,1) 
      timef(2) = a(2,1)
      if (dtime .lt. 1.d-30)  then 
           stop '---- ELMT24: dtime = 0 --> in.las richtig ?'
      endif

ccccccccccccccccccccccc

      CALL INP24 (2,d,imate,lrih,ieltyp,ss,tt,rr,wg,incr,ndofl,
     & nh1,nh2,iadr,nhis,plotv,nplotv,ndf,lint,ieul,nenh,iptyp,nhis3,
     &  nstr,nstrn,ifail,nq,nh4,lsnmtg,npar, 
     &  ndfv,nstrv,nnodv,ndm,ndfg,nst,indp,partem,icoup,nhisT,nhisM,
     &  ng)

c....backsubstitution for enhanced formulation


      if (ieltyp .eq. 3)   then
        nr = 2
        CALL COND24 (nr,s,smt,nel*ndf,nenh*ndf,p,pt,d(10),
     &     h(iadr(1)),h(iadr(2)),h(iadr(3)),h(iadr(4)),
     &     ul(1,2*nel+1),hno,g1,ndfv(2))
c....vorlaufig !!
         a(1,3) = g1
      endif
      CALL PZEROD(fmic2,5)
      CALL PZEROD(pt ,ndofl*ndf)
      CALL PZEROD(smt,ndofl*ndf*ndofl*ndf)
      CALL PZEROD(shp,ndofl*3)

c...loop over Gaussian points
      lintg = 0
      do 401 ig= 1,ng
c        CALL PGAUSS (lrih(ig),lint(ig),ss,tt,wg)

        CALL PGAUSS2 (lrih(ig),lint(ig),ss,tt,rr,wg)

c--------------------------------
c     loop over Gaussian points
c--------------------------------
      do 300 ll=1,lint(ig)
c........shape functions and material derivative


         CALL SHAP24 (xl         ,ndm    ,ss(ll)  ,tt(ll) ,rr(ll),
     &                shp,detj   ,iptyp   ,lint(ig)   ,ll    ,
     &                xj0        ,detj0  ,ieltyp  ,ifail  ,nnodv(1))

         if (ifail .gt. 0)    goto 350



c...Verbesserte Spannungen verwenden
c         lpv = npvpf(5)
          lpv = 0
c         CALL VERB24  (2    ,imate   ,ss     ,tt   ,rr   ,
c     &                ll   ,plotv   ,nplotv ,lint(ig) ,iptyp ,
c     &                d    ,verbsel,lpv     ,nel  ,shp   ,
c     &                ndm  ,verbskn   )


c........deformation gradient and B-matrices

         CALL GEOM24  (xl     ,ndm    ,ul    ,ndf   ,d     ,
     &                 shp    ,ff     ,ffn   ,incr  ,b     ,
     &                 nstr   ,nstrn  ,ndofl ,ieltyp,h(iadr(4)),
     &                 iptyp  ,h(iadr(5)),nenh,ifail,temp  ,
     &                 tempn  ,xu     ,xun   ,ndfv  ,nnodv , 
     &                 plotv  ,nplotv ,nplxu ,uln   ,ieul  ,
     &                 detff,gradev, thta)
         if (ifail .gt. 0)   goto 350



c........h(istory)-array addresses
c........hisn(1:nhis) <=> h(jh1)   // hisn1(1:nhis) <=> h(jh2)
         jh1=nh1+(lintg +ll-1)*nhis
         jh2=nh2+(lintg +ll-1)*nhis
         if (isw .eq. 8) then
             jh4=nh4+(ll-1)*lsnmtg
         else
             jh4=1
         endif

c......Temperatures for constitutive model
         tempM  = temp
         tempnM = tempn


c........Stresses, state variables and tangent for material model

         CALL MODL24  (d      ,ff     ,ffn    ,sig   ,dmat   ,
     &                 h(jh1) ,h(jh2) ,nhisM  ,nstr  ,nstrn  ,
     &                 incr   ,plotv  ,nplotv ,ifail ,iptyp  ,
     &                 tempM  ,tempnM ,ndf    ,timef ,volforc,
     &                 coordgp,sigmat ,shp    ,ndm   ,nel    ,
     &                 npar   ,energy ,h(jh4) ,lsnmtg,ieul  ,
     &                 detff  ,verbskn ,lpv ,fmic2,
     &                 ct21  ,ct32  ,nmicf, thta)

         if (ifail .gt. 0)    goto 350
         CALL MICRO24  (d, thta ,gradev  ,nstr ,
     &                  nstrn ,plotv ,nplotv,beta,
     &                  fmic ,ct42 ,
     &                  smic ,ct41  ,fmic2 ,nmicf,
     &                  hardmic, ct32)



c
c....Split of stress and tangent
         CALL SPLIT24 (ieul  ,ff    ,ffn   ,sig   ,dmat ,
     &                 nstr  ,nstrn ,
     &                 sigv  ,lrih  ,ig    ,ng,
     &                 ct21 )
c........insert plot variables for ina-plot
         if (ig .eq. 1)
     &   CALL INA24 (2,imate,ss,tt,rr,ll,plotv,nplotv,lint(1),iptyp,d)
c........calculate residual terms and element loads
         detj = detj*wg(ll)
         CALL PLOA24  (1     ,pt   ,d     ,b      ,sig   ,
     &                 ndf   ,shp  ,ndofl ,nstr   ,detj  ,
     &                 iptyp,ndm   ,xu     ,xun   ,dtime ,
     &                 ndfv ,nnodv ,partem,temp  ,tempn  ,
     &                 energy, ieul,detff ,icoup , fmic,
     &                 smic)


c........stiffness matrix
         CALL SMAT24   (b     ,smt   ,ndf    ,ndofl ,dmat ,
     &                  nstr  ,detj  ,iptyp  ,shp   ,ndm  ,
     &                  ndfv  ,nnodv ,partem ,dtime ,ieul ,
     &                  sig   ,xu    ,xun    ,detff ,icoup,
     &                  ct21, ct32, ct41, ct42, ff)
 300  continue
       lintg = lintg + lint(ig)
 401  continue

c-------------------------------
c.....End of Gaussian loop
c-------------------------------
c....condensation for enhanced formulation
      if (ieltyp .eq. 3)   then
        nr = 1
        CALL COND24 (nr,s, smt, nel*ndf,nenh*ndf,p,pt,d(10),
     &       h(iadr(1)),h(iadr(2)),h(iadr(3)),h(iadr(4)),
     &       ul(1,2*nel+1),hno,g1,ndfv(2))
c....vorlaeufig !!!
        a(1,2) = hno
      else
        CALL COP001 (pt,ndofl,ndf,p)
        CALL COP001 (smt,ndofl*ndf,ndofl*ndf,s)
      endif

  350 continue
      if (ifail .gt. 0)   then
         write(jfile,fmt='(''**** elmt24 is forced to be left'')')
         n = -999
      endif
      return

   4  continue
      return

c.... compute consistent mass matrix
   5  return

c.... compute the surface tractions
   7  return

      end

c**********************************************************************
      SUBROUTINE MODL24 (d      ,ff     ,ffn    ,sig   ,dmat   ,
     &                   his1   ,his2   ,nhis   ,nstr  ,nstrn  , 
     &                   incr   ,plotv  ,nplotv ,ifail ,iptyp  ,
     &                   temp   ,tempn  ,ndf    ,timef ,volforc,
     &                   coordgp,sigmat ,shp    ,ndm   ,nnode  ,
     &                   npar   ,energy ,snmtk  ,lsnmtg,ieul   ,
     &                   detff  ,verbskn,lpv, fmic2,
     &                   ct21  ,ct32  ,nmicf,thta)
c***********************************************************************
c     determine stresses and tangent modulus for 'imate':
c     ieul = 0: LAGRANGE formulation with 2. PK stresses
c            1: EULER formulation with Kirchhoff stresses
c***********************************************************************
      implicit double precision (a-h,o-z)
      INCLUDE 'iofile.inc'
      INCLUDE 'prlod.inc'
      parameter (n_h=2)
      dimension d(*),ff(3,3),sig(nstr),dmat(nstr,nstr),
     &          ffn(3,3),his1(nhis),his2(nhis),plotv(nplotv),
     &          volforc(3),coordgp(3),sigmat(3,3),eshmat(3,3),
     &          energy(10),timef(2),shp(ndm+1,*),verbskn(ndm+1,lpv)
      dimension fmic2(nmicf+4), ct32(nmicf,nstr),ct21(nstr,nmicf)
      dimension ih(n_h),h(n_h), gmet(6)
      character*10 tpvpf(30)
      data  gmet/1.d0, 1.d0, 1.d0, 0.d0,  0.d0, 0.d0/

      imate = int(d(4))
      imix  = 0
      jsw   = 4
      nstrn = nstr
      dtime = a(1,1)


      fmic2(2) = thta
      fmic2(3) = d(16)
      fmic2(4) = d(15)


      CALL FBMATN (jsw,isw,imate,incr,isym,nhis,nhis3,iptyp,
     &             nstrn,nq,npvpf5,tpvpf,
     &             ieul,d(21),npar,ff,ffn,temp,tempn,
     &             his1,his2,plotv,nplotv,
     &             sig,dmat,detff,ifail,dtime,timef,
     &             energy,volforc,coordgp,
     &             n_p,ih,verbskn ,h,h,h,
     &             imix,dum2,dum3,h,gmet,
     &             shp, ndm,nel,verbskn,lpv, 
     &             fmic2, ct21,ct32,h,h, nmicf,nh, nh, nh,nh)

      jj= jsw

      return

      end

c***********************************************************************
      SUBROUTINE SHAP24  (xl   ,ndm   ,ss     ,tt   ,rr    ,
     &                    shp  ,detj  ,iptyp  ,lint ,ll    ,
     &                    xj0  ,detj0 ,ieltyp ,ifail,nnode )
c***********************************************************************
c     shape function, determinant of Jacobian,
c     material derivative of shape functions
c***********************************************************************
      implicit double precision (a-h,o-z)
      common /eldata/ DM,N,MA,MCT,IEL,NEL
      INCLUDE 'iofile.inc'
      dimension xl(ndm,nnode),shp(ndm+1,12),r(8),s(8),t(8),xs(3,3),
     &          sx(3,3), xj0(ndm,ndm)
      data  s/-0.5, 0.5, 0.5,-0.5,-0.5, 0.5, 0.5,-0.5/,
     &      t/-0.5,-0.5, 0.5, 0.5,-0.5,-0.5, 0.5, 0.5/,
     &      r/-0.5,-0.5,-0.5,-0.5, 0.5, 0.5, 0.5, 0.5/
      data d025,d05,d1,d2 /0.25d0,0.5d0,1.0d0,2.0d0/

c....form 8-node quadrilateral shape functions
      if (nel .eq. 8) then
        do 100 i = 1,8
        shp(4,i) = (0.5+s(i)*ss)*(0.5+t(i)*tt)*(0.5+r(i)*rr)
        shp(1,i) = s(i)*(0.5+t(i)*tt)*(0.5+r(i)*rr)
        shp(2,i) = t(i)*(0.5+s(i)*ss)*(0.5+r(i)*rr)
        shp(3,i) = r(i)*(0.5+s(i)*ss)*(0.5+t(i)*tt)
  100   continue

      else
        stop '*** shap24: nel must be 8 '
      endif

c....construct jacobian xs
c     X,xi <=> xs(1,1) // X,eta <=> xs(1,2)
c     Y,xi <=> xs(2,1) // Y,eta <=> xs(3,3)

      do 110 i = 1,ndm
      do 110 j = 1,ndm
      xs(i,j)  = 0.0d0
      do 110 k = 1,nel
 110  xs(i,j)  = xs(i,j) + xl(i,k)*shp(j,k)

c....construct inverse of jacobian

      icheck = 1
      CALL C3INV(xs,sx,detj,icheck,6)
      if (detj .le. 0.0d0)   then
          write (jfile,1000) n
          ifail = 1
          return
cccc      stop '**** shap24: singular jacobian '
      endif

c....material derivatives of shapes: Grad N,X = J^-T Grad N,xi
      do 120 k = 1,nel
      dum1 = shp(1,k)
      dum2 = shp(2,k)
      dum3 = shp(3,k)
      shp (1,k) = dum1*sx(1,1) + dum2*sx(2,1)  + dum3*sx(3,1)
      shp (2,k) = dum1*sx(1,2) + dum2*sx(2,2)  + dum3*sx(3,2)
      shp (3,k) = dum1*sx(1,3) + dum2*sx(2,3)  + dum3*sx(3,3)
 120  continue

c....material derivatives for enhanced formulation

      if (ieltyp .eq. 3)   then
        if (ll .eq. 1)   then
c......inverse Jacobian at the center
          CALL PZEROD(xs,9)
          do 127 i = 1,3
          do 127 k = 1,8
          xs(i,1) = xs(i,1) + s(k)*xl(i,k)*0.25d0
          xs(i,2) = xs(i,2) + t(k)*xl(i,k)*0.25d0
          xs(i,3) = xs(i,3) + r(k)*xl(i,k)*0.25d0
  127     continue
          icheck = 1
          CALL C3INV(xs,xj0,detj0,icheck,6)
        endif

c.....G = |G_1,G_2,G_3| = detj0/detj J_0^(-T) E, E = | ss   0   0  |
c                                                    |  0   tt  0  |
c                                                    |  0   0  rr  |
c.....use of shp(*,9,10,11) array
        hh = detj0 / detj
        do 121 j = 1,3
        if (j .eq. 1 ) xsi = ss
        if (j .eq. 2 ) xsi = tt
        if (j .eq. 3 ) xsi = rr
        do 121 i = 1,3
        shp(i,8+j) = hh*xj0(j,i) * xsi
  121   continue
      endif

      return
1000  format('---- ELMT24: detj  negative,  element  ',i5)
      end


c***********************************************************************
      SUBROUTINE GEOM24 (xl   ,ndm     ,ul    ,ndf   ,d     ,
     &                   shp  ,ff      ,ffn   ,incr  ,b     ,
     &                   nstr ,nstrn   ,ndofl ,ieltyp,alpha ,
     &                   iptyp,alphan  ,nenh  ,ifail ,temp  ,
     &                   tempn,xu      ,xun   ,ndfv  ,nnodv ,
     &                   plotv,nplotv  ,nplxu ,uln   ,ieul  , 
     &                   detff,gradev, thta )
c***********************************************************************
c     calculate geometrical terms:
c     -- Strains
c     -- B-matrices
c***********************************************************************
      implicit double precision (a-h,o-z)
      dimension xl(ndm,nel),ul(ndf,2*nel),uln(ndf*2*nel),d(*),
     &     shp(ndm+1,12),ff(3,3),ffn(3,3),ffin(3,3),
     &     b(nstr,ndf,ndofl),alpha(ndf*nenh),alphan(ndf*nenh), 
     &     ndfv(5),nnodv(5), xu(ndf,ndm), xun(ndf,ndm),
     &     plotv(nplotv),gradev(ndm),gradevn(3)
      common /cdata/  numnp,numel,nummat,nen,neq,ipr
      common /eldata/ dm,n,ma,mct,iel,nel
      INCLUDE 'iofile.inc'
      data d00,d1 /0.d0,1.d0/

c----------------------------
c.....Def. Gradient
c----------------------------

      CALL DEFG24  (ul    ,ndm  ,shp   ,xu   , ieltyp ,
     &              nel   ,ndf  ,alpha,nenh  ,nnodv  ,
     &              iptyp ,ndfv ,ff    ,nstrn,0 ,gradev,
     &              thta)

c....determinant
      detff=det33(ff)
      if (detff .le. 0.d0)   then
          write (jfile,fmt='(''**** Def.gra. is singular, n= '',i4)')n
          ifail = 1
          return
ccccc     stop '**** geom24: singular def-gra'
      endif



c...incremental procedures
      if (incr .gt. 0)   then
        do 15 in = 1,nel
        do 15 jn = 1,ndf
        jh = (in-1)*ndf+jn
        uln(jh) = ul(jn,in) - ul(jn,nen+in)
  15    continue

        CALL DEFG24  (uln   ,ndm  ,shp    ,xun  ,ieltyp ,
     &                nel   ,ndf  ,alphan ,nenh ,nnodv  ,
     &                iptyp ,ndfv ,ffn    ,nstrn,0 ,gradevn,
     &                thtan)

      endif

c-----------------------------------------
c    (i) B-matrices: LAGRANGE formulation
c-----------------------------------------
      if (ieul .eq. 0)   then
           CALL PZEROD(b,ndofl*ndf*nstr)
           do 350 k = 1,ndofl
           do 350 i = 1,(ndfv(1)-1)
           b(1,i,k) =  ff(i,1)*shp(1,k)
           b(2,i,k) =  ff(i,2)*shp(2,k)
           b(3,i,k) =  ff(i,3)*shp(3,k)
           b(4,i,k) =  ff(i,1)*shp(2,k) + ff(i,2)*shp(1,k)
           b(5,i,k) =  ff(i,2)*shp(3,k) + ff(i,3)*shp(2,k)
           b(6,i,k) =  ff(i,1)*shp(3,k) + ff(i,3)*shp(1,k)
  350      continue
c-----------------------------------------
c    (ii) B-matrices: EULER formulation
c-----------------------------------------
      else
c....inverse of deformation gradient

      icheck = 1
      CALL C3INV(ff,ffin,detff,icheck,6)
      if (detff .le. 0.0d0)   then
          write (jfile,1000) n
          ifail = 1
          return
1000  format('**** geom24: detff is  negative in element  ',i5)
cccc      stop '**** geom24: singular def.-grad. '
      endif

c....spatial derivatives:        grad(N_k) = F^(-T) Grad(N_k)
c....and enhanced spatial part:        g_k = F^(-T) G_k
      in = 1
      do 130 k = 1,ndofl
        dum1=shp(1,k)
        dum2=shp(2,k)
        dum3=shp(3,k)
        shp(1,k) = dum1*ffin(1,1) + dum2*ffin(2,1) + dum3*ffin(3,1)
        shp(2,k) = dum1*ffin(1,2) + dum2*ffin(2,2) + dum3*ffin(3,2)
        shp(3,k) = dum1*ffin(1,3) + dum2*ffin(2,3) + dum3*ffin(3,3)
 130  continue

      do 300 k = 1,ndofl
        b(1,1,k)=shp(1,k)
        b(2,2,k)=shp(2,k)
        b(3,3,k)=shp(3,k)
        b(4,1,k)=shp(2,k)
        b(4,2,k)=shp(1,k)
        b(5,2,k)=shp(3,k)
        b(5,3,k)=shp(2,k)
        b(6,1,k)=shp(3,k)
        b(6,3,k)=shp(1,k)
  300 continue
      endif


      return
      end

c***********************************************************************
      SUBROUTINE DEFG24  (ul    ,ndm  ,shp  ,xu    ,ieltyp  ,
     &                    nel   ,ndf  ,alpha,nenh  ,nnodv   ,
     &                    iptyp ,ndfv ,ff   ,nstrn ,nr, gradev,
     &                    thta)
c***********************************************************************
c     nr = 1: Calculate deformation gradient
c        = 2: displacement gradient
c***********************************************************************
      implicit double precision (a-h,o-z)
      dimension ul(ndf,2*nel),alpha(ndf,nenh), xu(ndm,ndm),
     &          shp(ndm+1,12),  ndfv(5),nnodv(5),  ff(3,3),
     &          gradev(ndm)
      data d00,d1 /0.d0,1.d0/

c....material displacement gradient Grad u and grad_ev
      CALL PZEROD(xu,ndm*ndm) ! ndm* ndf
      CALL PZEROD(gradev,3)
      CALL PZEROD(ff,9)


C....grad U= dU/dX
      do ii = 1,ndm
        do jj = 1,3
           xu(ii,jj) = 0.d0
           do k = 1,nel
             xu(ii,jj) = xu(ii,jj) + ul(ii,k)*shp(jj,k)
           enddo
        enddo
      enddo

c...Gradient of micromorphic degree of freedoom

c        do i = 1,3
c           gradev(i) = 0.d0
c           do j = 1,nel
c             gradev(i) = gradev(i) + ul(ndm+1,j)*shp(i,j)
c           enddo
c        enddo

        do  k=1,nel
        gradev(1) = gradev(1) + ul(4,k)*shp(1,k)
        gradev(2) = gradev(2) + ul(4,k)*shp(2,k)
        gradev(3) = gradev(3) + ul(4,k)*shp(3,k)
        enddo
c.... inteorpolated degree of freedom
        thta= 0.d0
        do k = 1,nel
             thta = thta + ul(4,k)*shp(4,k)
        enddo

      do i = 1,3
      do j = 1,3
         ff(i,j) = xu(i,j) 
      enddo
      enddo

      if (nr .eq. 0)  then 
        ff(1,1) = ff(1,1) + d1
        ff(2,2) = ff(2,2) + d1
        ff(3,3) = ff(3,3) + d1
      endif
 

      return
      end

c***********************************************************************
      SUBROUTINE PLOA24  (nr    ,p    ,d       ,b    ,sig   ,
     &                    ndf   ,shp  ,ndofl   ,nstr ,detj  ,
     &                    iptyp ,ndm  ,xu      ,xun  ,dtime ,
     &                    ndfv  ,nnodv,partem ,temp ,tempn  ,
     &                    energy,ieul ,detff  ,icoup, fmic,
     &                    smic )
c***********************************************************************
c     calculate residual terms and,
c     if nr .gt. 0 also element loads
c***********************************************************************
      implicit double precision (a-h,o-z)
      INCLUDE 'prlod.inc'
      common /eldata/ dm,n,ma,mct,iel,nel
      dimension d(*),p(ndf,ndofl),b(nstr,ndf,ndofl),sig(nstr),
     &          shp(ndm+1,12), xu(ndf,ndm),xun(ndf,ndm),
     &          ndfv(5), nnodv(5),partem(10),energy(10),
     &          smic(ndm)

c....(i) LAGRANGE formulation
      if (ieul .eq. 0)   then
         do 101 inode = 1,ndofl
         do 100 k = 1,nstr
         p(1,inode) = p(1,inode) - b(k,1,inode)*sig(k)*detj
         p(2,inode) = p(2,inode) - b(k,2,inode)*sig(k)*detj
         p(3,inode) = p(3,inode) - b(k,3,inode)*sig(k)*detj
 100     continue
         resmi  =  smic(1)*shp(1,inode)
     &           + smic(2)*shp(2,inode)
     &           + smic(3)*shp(3,inode)
     &           + fmic*shp(4,inode)
          p(4,inode) = p(4,inode) - resmi*detj
 101     continue



c....(ii) EULER formulation

      else
      do 200 in=1,ndofl
         dum1 = b(1,1,in)*sig(1)+b(4,1,in)*sig(4)+b(6,1,in)*sig(6)
         dum2 = b(2,2,in)*sig(2)+b(4,2,in)*sig(4)+b(5,2,in)*sig(5)
         dum3 = b(3,3,in)*sig(3)+b(5,3,in)*sig(5)+b(6,3,in)*sig(6)
         p(1,in) = p(1,in) - dum1*detj
         p(2,in) = p(2,in) - dum2*detj
         p(3,in) = p(3,in) - dum3*detj
 200  continue
      endif


c-----------------------------------------------------------------
c...Temperaturanteil 
c-----------------------------------------------------------------

      jdf = ndfv(1)   ! vgl DEFG04

c      if (icoup .eq. 0)  then 
c           write(jfile,fmt='('' **** PLOA24: icoup = '',i4,
c     &       '' (fully) not implemented'')') icoup
c           stop'**** inp24-1: icoup not implemented'
c         dis = energy(5) 
c      else
c         dis = energy(6) 
c      endif


c....load per unit volume
      in = 1
      if (nr .gt. 0)   then
        dloadx = d(6)
        dloady = d(7)
        dloadz = d(8)
        dloadp= d(9) !
c....vorlaeufig !!!!!!!!
        prop = 1.0d0
        do 300 inode=1,nel
          p(1,inode) = p(1,inode) + prop*shp(ndm+1,inode)*dloadx*detj
          p(2,inode) = p(2,inode) + prop*shp(ndm+1,inode)*dloady*detj
          p(3,inode) = p(3,inode) + prop*shp(ndm+1,inode)*dloadz*detj
          p(4,inode) = p(4,inode) + prop*shp(ndm+1,inode)*dloadp*detj
 300    continue
      endif

      return
      end



c***********************************************************************
      SUBROUTINE SMAT24 (b     ,s     ,ndf    ,ndofl ,cc    ,
     &                   nstr  ,detj  ,iptyp  ,shp   ,ndm   ,
     &                   ndfv  ,nnodv ,partem ,dtime ,ieul  ,
     &                   sig   ,xu    ,xun    ,detff ,icoup ,
     &                   ct21, ct32, ct41,ct42, ff)
ccc (b,s,ndf,ndofl,cc,sig,shp,detj,nstr,ieul,iptyp)
c***********************************************************************
c    calculate stiffness matrices
c***********************************************************************
      implicit double precision (a-h,o-z)
      dimension b(nstr,ndf,ndofl), cc(nstr,nstr),
     &          s(ndofl*ndf,ndofl*ndf),sig(nstr),shp(ndm+1,12),
     &          xu(ndf,ndm),xun(ndf,ndm) 
      dimension ndfv(5) ,nnodv(5), partem(10) 
      dimension ssm(4,4), btd(3,6)
      dimension xmass(8,8), xkmat(8,8),grt(3)
      dimension ct21(6), ct32(6), ct41(3,3), ff(3,3),ct3(3,3),
     &          ct2(3,3)



      CALL PZEROD(ct3,3*3)
      CALL FBUMSP4(ct32,ct3,6)
      CALL PZEROD(ct2,3*3)
      CALL FBUMSP4(ct21,ct2,6)
c----------------------------------------------------------------------
c...Mechanical part
c----------------------------------------------------------------------

      do 500 kn=1,ndofl
      do 500 jn=1,ndofl


      CALL PZEROD (ssm,16)
      if (ieul .eq. 0)   then

c--------------------------------------------------
c....(i) material part for LAGRANGE formulation
c--------------------------------------------------

          do 99 i=1,ndf-1
          do 99 j=1,ndf-1
          do 99 k = 1,nstr
          do 99 l = 1,nstr
          ssm(i,j) = ssm(i,j) + b(k,i,kn)*cc(k,l)*b(l,j,jn)
 99       continue

      else
c---------------------------------------------
c....(ii) material part for EULER formulation
c---------------------------------------------
        if (jn .eq. 1)   then
          do 501 i = 1,6
          btd(1,i)=b(1,1,kn)*cc(1,i)+b(4,1,kn)*cc(4,i)+b(6,1,kn)*cc(6,i)
          btd(2,i)=b(2,2,kn)*cc(2,i)+b(4,2,kn)*cc(4,i)+b(5,2,kn)*cc(5,i)
          btd(3,i)=b(3,3,kn)*cc(3,i)+b(5,3,kn)*cc(5,i)+b(6,3,kn)*cc(6,i)
  501     continue
        endif

       do  502 i = 1,3
       ssm(i,1)=btd(i,1)*b(1,1,jn)+btd(i,4)*b(4,1,jn)+btd(i,6)*b(6,1,jn)
       ssm(i,2)=btd(i,2)*b(2,2,jn)+btd(i,4)*b(4,2,jn)+btd(i,5)*b(5,2,jn)
       ssm(i,3)=btd(i,3)*b(3,3,jn)+btd(i,5)*b(5,3,jn)+btd(i,6)*b(6,3,jn)
 502   continue
      endif

c------------------------
c....geometric part
c------------------------

      in = 1
      geo=  (  shp(1,kn)*sig(1) + shp(2,kn)*sig(4)
     &       + shp(3,kn)*sig(6))*shp(1,jn)
     &     +(shp(1,kn)*sig(4)+shp(2,kn)*sig(2)
     &       +shp(3,kn)*sig(5))*shp(2,jn)
     &     +(shp(1,kn)*sig(6)+shp(2,kn)*sig(5)
     &      +shp(3,kn)*sig(3))*shp(3,jn)
c------------------------
c....micro parts
c------------------------
c....Term K_u_phi
          DO i=1,3
          ssm(i,4) = 0.d0
            DO k=1 , 3
              DO l=1 ,3
              ssm(i,4)=  ssm(i,4)+
     &        shp(l,kn)*ff(i,k)*ct2(k,l)*shp(4,jn)
              ENDDO
            ENDDO
          ENDDO
c.... K_phi_u / Hamdoun
          DO i=1, 3
          ssm(4,i) = 0.d0
            DO k=1 , 3
              DO l=1 ,3
              ssm(4,i)=  ssm(4,i)+
     &        shp(4,kn)*ct3(k,l)*ff(i,k)*shp(l,jn)
              ENDDO
            ENDDO
          ENDDO
c... K_phi_phi  / Hamdoun
          ssm(4,4)= shp(1,kn)*ct41(1,1)*shp(1,jn)
     &            + shp(2,kn)*ct41(2,2)*shp(2,jn)
     &            + shp(3,kn)*ct41(3,3)*shp(3,jn)
     &            + shp(4,kn)*ct42*shp(4,jn)



c...Insert knto array

      ia=(kn-1)*ndf
      ja=(jn-1)*ndf
      s(ia+1,ja+1) = s(ia+1,ja+1) + (ssm(1,1)+geo)*detj
      s(ia+1,ja+2) = s(ia+1,ja+2) +  ssm(1,2)     *detj
      s(ia+1,ja+3) = s(ia+1,ja+3) +  ssm(1,3)     *detj
      s(ia+1,ja+4) = s(ia+1,ja+4) +  ssm(1,4)     *detj
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
      s(ia+2,ja+1) = s(ia+2,ja+1) +  ssm(2,1)     *detj
      s(ia+2,ja+2) = s(ia+2,ja+2) + (ssm(2,2)+geo)*detj
      s(ia+2,ja+3) = s(ia+2,ja+3) +  ssm(2,3)     *detj
      s(ia+2,ja+4) = s(ia+2,ja+4) +  ssm(2,4)     *detj
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
      s(ia+3,ja+1) = s(ia+3,ja+1) +  ssm(3,1)     *detj
      s(ia+3,ja+2) = s(ia+3,ja+2) +  ssm(3,2)     *detj
      s(ia+3,ja+3) = s(ia+3,ja+3) + (ssm(3,3)+geo)*detj
      s(ia+3,ja+4) = s(ia+3,ja+4) +  ssm(3,4)     *detj
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
      s(ia+4,ja+1) = s(ia+4,ja+1) +  ssm(4,1)     *detj
      s(ia+4,ja+2) = s(ia+4,ja+2) +  ssm(4,2)     *detj
      s(ia+4,ja+3) = s(ia+4,ja+3) +  ssm(4,3)     *detj
      s(ia+4,ja+4) = s(ia+4,ja+4) +  ssm(4,4)     *detj
  500 continue


      return
      end

c***********************************************************************
      SUBROUTINE COND24 (nr   ,s    ,smt  ,nu    ,na  ,
     &                   pu   ,pt   ,alpls,sua   ,saa ,
     &                   pa   ,alpha,du   ,hnorm2,g1  ,
     &                   ndfv2)
c***********************************************************************
c     nr = 1:
c       condensation of stiffness matrices and rhs
c         (K_uu  K_ua)  d_u  = p_u
c         (K_au  K_aa)  d_a  = p_a
c
c    ---> (K_uu - K_ua Kaa^-1 K_au) d_u = p_u - Kua K_aa^-1 p_a
c
c      nr = -1: Only condensation of rhs
c
c      nr = 2:
c        Update of alpha according to
c        alpha = alpha + da, d_a = K_aa^(-1)(p_a - K_au d_u)
c      nr = -2: initialize alpha
c
c      Note.: alpls is the LS parameter for the global iteration  !!
c
c***********************************************************************
      implicit double precision (a-h,o-z)
      parameter (nuh = 32,nah = 12)  !EAS
      dimension s(nu,nu), smt(nu+na,nu+na),pu(nu), pt(nu+na),
     &          sua(nu,na),saa(na,na),pa(na),du(nu),alpha(na)
      dimension suaa(nah*nuh),
     &          suaau(nuh*nuh),huaa1(nuh), saah(nah*nah)

      ng = nu + na

      if (nr .eq.  1)   goto 100
      if (nr .eq. -1)   goto 110
      if (nr .eq.  2)   goto 200
      if (nr .eq. -2)   goto 210

c....nr = 1: condensation of matrix
c-----------------------------------

 100  continue
c....K_aa^-1
      CALL EXTMAT(smt,ng,ng,saah,na,na,nu,nu)

c...Temp und EAS:  Diagonalelemente mit eins auffuellen
      if (ndfv2 .gt. 0)  then
        ndmh = 3
        nenh = 3
        do i=1,nenh
           ij = (i-1)*(na*(ndmh+1))+ndmh*na+(i-1)*(ndmh+1)+ndmh+1 
           saah(ij) = 1.d0
         enddo
      endif 


      CALL MATINV(saa,saah,na)
c....K_ua * K_aa^-1 * K_au
      CALL EXTMAT(smt,ng,ng,sua,nu,na,0,nu)
      CALL MUL01(sua, saa,nu,na,na,suaa)
      CALL MUL03(suaa,sua,nu,na,nu,suaau)

c....S_uu = K_uu - K_ua * K_aa^-1 * K_au

      do 380 i=1,nu
      do 380 j=1,nu
      ij = (j-1)*nu+i
      s(i,j) = smt(i,j)-suaau(ij)
 380  continue
      goto 120

c-----------------------------------
c....nr = -1: condensation of rhs
c-----------------------------------

 110  continue
      CALL MUL01(sua, saa,nu,na,na,suaa)
 120  continue
      CALL EXTMAT(pt ,ng,1,pa,na,1,nu,0)
c....K_ua * K_aa^-1 * h
      CALL MUL01(suaa,pa,nu,na,1,huaa1)

      hnorm2 = 0.d0
      do 385 i = 1,na
      hnorm2 = hnorm2 + pa(i)*pa(i)
 385  continue

      do 390 i=1,nu
      pu(i) = pt(i)-huaa1(i)
 390  continue
      return

c--------------------------------
c.....nr = 2: backsubstitution
c--------------------------------
 210  CALL PZEROD(alpha,na)

 200  continue
      CALL MUL02(sua,du,na,nu,1,huaa1)
      do 20 i = 1,na
   20 pa(i) = pa(i) - huaa1(i)
      CALL MUL01(saa,pa,na,na,1,huaa1)

      g1 = 0.d0
      do 21 i = 1,na
      g1 = g1 + huaa1(i)*pa(i)
   21 alpha(i) = alpha(i) + alpls*huaa1(i)

      return
      end

c***********************************************************************
      SUBROUTINE INA24 (nr,imate,ss,tt,rr,ll,plotv,nplotv,linth,iptyp,d)
c***********************************************************************
c     nr = 1: definition of plot variables and GP
c     nr = 2: insert plot variables
c***********************************************************************
      implicit double precision (a-h,o-z)
      INCLUDE 'plotf'
      INCLUDE 'iofile.inc'
      parameter (n_h=2)
      dimension ss(9),tt(9),rr(9),plotv(nplotv),d(*)
      dimension h(n_h),ih(n_h)

      goto (1,2)  nr
c-------------------------------------
c....define plot varibles and GP
c-------------------------------------
  1   continue
cccc      CALL PGAUSS2 (lricht,linth,ss,tt,rr,wg)
      lint = linth
      tpvpf(1) = 'SXX       '
      tpvpf(2) = 'SYY       '
      tpvpf(3) = 'SZZ       '
      tpvpf(4) = 'SXY       '
      tpvpf(5) = 'SYZ       '
      tpvpf(6) = 'SXZ       '
      npvpf(5) = 6
C  !! RDM: 04.04.04  (fuer elma, hoffentlich kompatibel mit ...)
      npvpf(1) = lint
      jsw = 3
      imix = 0 
      CALL FBMATN (jsw,isw,imate,incr,isym,n_h,nhis3,iptyp,
     &             n_h,nq,npvpf(5),tpvpf,
     &             ieul,d(21),npar,h,h,temp,tempn,
     &             h,h,plotv,nplotv,
     &             h,h,detff,ifail,dtime,
     &             h,h,h,h,
     &             n_p,ih,h,h,h,h,
     &             imix,dum2,dum3,h,h,
     &             h, n_h, n_h, h, nh, 
     &             h,h,h,h,h, nh,nh, nh, nh,nh)

      d(70) = npvpf(5)
      tpvpf(npvpf(5) +1) = 'SMIC1     '
      tpvpf(npvpf(5) +2) = 'SMIC2     '
      tpvpf(npvpf(5) +3) = 'SMIC3     '
      tpvpf(npvpf(5) +4) = 'DNL    '

      npvpf(5) =  npvpf(5)  + 4
      igp = 1
      do 17 ll=1,lint
      posgp(igp)   = ss(ll)
      posgp(igp+1) = tt(ll)
      posgp(igp+2) = rr(ll)
  17  igp = igp + 3
      return
c------------------------------
c...insert plot variables
c------------------------------
   2  continue
      lpv = npvpf(5)
      isig = (ll-1)*lpv
      do 351 j=1,lpv
      isig = isig + 1
 351  prozg(isig) = plotv(j)
      return
      end

c***********************************************************************
      SUBROUTINE INP24  (nr    ,d     ,imate ,lrih ,ieltyp ,
     &                   ss    ,tt    ,rr    ,wg     ,incr   ,
     &                   ndofl ,nh1   ,nh2   ,iadr   ,nhis   ,
     &                   plotv ,nplotv,ndf   ,lint   ,ieul   ,
     &                   nenh  ,iptyp ,nhis3 ,nstr   ,nstrn  ,
     &                   ifail ,nq    ,nh4   ,lsnmtg ,npar,   
     &                   ndfv  ,nstrv ,nnodv  ,ndm   ,ndfg   ,
     &                   nst   ,indp  ,partem ,icoup ,nhisT  ,
     &                   nhisM,ng )

c***********************************************************************
c     prepare for 'elmt24'
c     nr = 1: input element and material data, determine array seize
c          2: prepare for gaussian loop
c***********************************************************************
      implicit double precision (a-h,o-z)
      INCLUDE 'iofile.inc'
      common /eldata/ dm,n,ma,mct,iel,nel
      parameter (n_h=2)
      dimension d(*),ss(9),tt(9),rr(9),wg(9),plotv(nplotv),iadr(10)
      dimension h(n_h),ih(n_h),lrih(2),lint(2)
      dimension ndfv(5),nstrv(3),nnodv(5),indp(5),partem(10)
      character*10 tpvpf(30)

      ifail = 0
      do i = 1,5
        ndfv(i)  = 0 
        nnodv(i)  = 0 
      enddo

      if (nr .eq. 1)  then
        read (ifile,*) lricht,ieltyp,ieul,imate,iptyp,(d(i),i=6,7)
        d(1)  = lricht
        d(2)  = ieltyp
        d(3)  = ieul
        d(4)  = imate
        d(5)  = iptyp
      else
        lricht = int(d(1))
        ieltyp = int(d(2))
        ieul   = int(d(3))
        imate  = int(d(4))
        iptyp  = int(d(5))
      endif

c.... Micromorphic data
      if (nr .eq. 1)  then

      read (ifile,*) (d(i), i = 11,16)

      ndfv(2)   = int(d(11))
      nnodv(2)  = int(d(12))
      icoup     = int(d(13))
      xintsc    = d(14)
      beta      = d(15)
      harmic    = d(16)

      

      endif

c....intern: set iptyp = 4 for 3d-element
      iptyp = 4

c...Dimension ofstresses
      nstr  = 6

c....Number of unknowns
      nenh = 0
      if (ieltyp .eq. 1) then
               ndofl = 8
      else if (ieltyp .eq. 3) then
               nenh = 3
               ndofl = 8 + nenh
      else
           write(jfile,fmt='('' **** inp24-1: ieltyp = '',i4,
     &       '' not implemented'')')ieltyp
           stop'**** inp24-1: ieltyp not implemented'
      endif

c level 
c...Nonlocal variables

      ndfv(1)  = 0
      nstrv(1) = 0
      nnodv(1) = 0
      do i = 1,3
          nstrv(i) = 0
      enddo

cc    nstrv(2) = 2
cc    if (nnodv(3) .gt. 0)  nstrv(3) = 2

c...Mechanical problem

      if (iptyp .gt. 0)  then
          ndfv(1)  = 4 !3 damals
          nstrv(1) = nstr
          nnodv(1) = ndofl
      endif

cc         write(jfile,fmt='('' **** inp24-4: imatp = '',i4,
cc   *       '' not implemented'')')imatp
cc         stop'**** inp24-4: imatp not implemented'
cc      endif

c...Check number degrees of freedom per node

      ndfg = ndfv(1) + ndfv(2) + ndfv(3) + ndfv(4) + ndfv(5)
c...Number of plot variables for gradients
cc    nplxu    = ndfg*3  ! ndm

      if (nr .gt. 1)   then
c       if (ndfg .ne. ndf)   then
c          write (jfile,fmt='(''**** Error in inp24 : '',
c     &    '' imatp = '',i4,  /,
c     &    ''**** ndfg =  '',i4,'' .ne. ndf = '',i4)') imatp, ndfg,ndf
c               stop'**** inp24: ndfg ne ndf  '
c        endif

c...Check total number degrees of freedom

        nodflg = 0
        nn = 0
        do in = 1,5
          if (ndfv(in) .ne. 0) then 
              nn = nn + 1
              nodflg = nodflg + nnodv(in)*ndfv(in)
          endif
        enddo
cc      if (nn .eq. 3 ) nodflg = nodflg + 5
c..Enhanced formulation
        if (ndfv(1) .ne. 0 ) nodflg = nodflg - nenh*ndfv(1)
        if (ndfv(3) .ne. 0 .and. nel .gt. 4) nodflg = nodflg + 5
        if (nodflg .ne. nst)   then

            write (jfile,fmt='(''**** Error in inp24 : '',
     &      '' imatp = '',i4,  /,
     &    ''**** nodflg =  '',i4,'' .ne. nst = '',i4)') imatp,nodflg,nst
           stop'**** inp24: nodflg ne nst  '
         endif
      endif


      if (lricht .lt. 10)  then
          lrih(1) = lricht
           ng = 1
      else if (lricht .lt. 100)  then
           lrih(1)  = lricht/10
           lrih(2)  = lricht - (lricht/10)*10
           ng = 2
      else
          stop '**** INP24: lricht > 100'
      endif

c....Gaussian points
c      CALL PGAUSS2 (lricht,lint,ss,tt,rr,wg)
c....Gaussian points
      lintg = 0
      do ig= ng,1,-1   ! Rueckwaerts !!
        CALL PGAUSS2 (lrih(ig),lint(ig),ss,tt,rr,wg)
        lintg = lintg + lint(ig)
      enddo

c---------------------------------
c....nr= 1: input element data
c---------------------------------

      if (nr .eq. 1)    then

ccc      if (ieltyp .eq. 2 .and. lricht .ne. 3)   then
ccc          write (jfile,fmt='(''**** Warning from ELMT24: '',/,
ccc     &    ''**** Integration order '',i4,
ccc     &    '' not appropriate  for Q2-ELMENT '')') lricht
ccc          if (lricht .lt. 3 .or. lricht .eq. 5)   then
ccc            write (jfile,fmt='(''**** Order is set to  3'')')
ccc            d(1)   = 3
ccc            lricht = 3
ccc           endif
ccc      endif

       if (ieltyp .eq. 3 .and. lrih(1) .ne. 5)   then
          write (jfile,fmt='(''**** Warning from ELMT24: '',/,
     &    ''**** Integration order '',i4,
     &    '' not appropriate  for Q1/E9-ELEMENT '')') lrih(1)
          if (lrih(1) .ne. 2 .and. lrih(1) .ne. 5)   then
           write(jfile,fmt='('' **** inp24-11: lricht = '',i4,
     &       '' leads to errors for ieltyp = 3 '')')lrih(1)
           stop'**** inp24-11: lricht leads to errors '
          endif
       endif

       nh1 = 0
       if (ieltyp .eq. 3) then
          nh1 = nh1 + nenh*ndf*(8*ndf+nenh*ndf) + nenh*ndf + nenh*ndf
       endif

       write(jfile,1000) lricht,ieltyp,ieul,imate,iptyp,(d(i),i=6,9)
1000     format(5x,'ELMT24 (3d Element): Element data:',/
     &   7x,'integration...............................d1..',i5,/,
     &   7x,'type of el: 1= Q1, 3=Q1/E9................d2..',i5,/,
     &   7x,'formulation: 0 = mat, 1 = spat............d3..',i5,/,
     &   7x,'imate.....................................d4..',i5,/,
     &   7x,'type of prbl.(intern).....................d5..',i5,/,
     &   7x,'X-load per unit volume....................d6..',g12.5,/,
     &   7x,'Y-load per unit volume....................d7..',g12.5,/,
     &   7x,'Z-load per unit volume....................d7..',g12.5,/,
     &   7x,'P-load per unit volume....................d7..',g12.5)

       if (icoup .gt. 0 ) then
       write(jfile,1001) (d(i),i=14,16)
1001     format(5x,'ELMT24 (3d Element): micro data:',/
     &   7x,'length scale  ............................d14..',g12.5,/,
     &   7x,'Z.........................................d15..',g12.5,/,
     &   7x,'hardmic...................................d16..',g12.5)
       endif
      endif


c-----------------------------------------------------------------
c**** Determine array seize for history values (at  e a c h  GP)
c**** and, for nr = 1, input material data
c-----------------------------------------------------------------
      nhis  = 0
      incr  = 0
      nhis3 = 1

      jsw  = nr
      imix = 0 
      CALL FBMATN (jsw,isw,imate,incr,isym,nhisM,nhis3,iptyp,
     &             n_h,nq,npvpf5,tpvpf,
     &             ieul,d(21),npar,h,h,temp,tempn,
     &             h,h,plotv,nplotv,
     &             h,h,detff,ifail,dtime,h,h,h,h,
     &             n_p,ih,h,h,h,h,
     &             imix,dum2,dum3,h,h,
     &             h, n_h, n_h,h, n_h,  
     &             h,h,h,h,h, nh,nh, nh, nh,nh)

c...Temperature
      if (ndfv(2) .eq. 0)  then 
          nhisT = 0
      else
          nhisT = 1
      endif
      nhis  = nhisM + nhisT

c..dimension for Material forces

      lsnmtg = 12


c-------------------------------------------------
c....nr = 1: determine total array seize and exit
c-------------------------------------------------
      if (nr .eq. 1)   then
        itype = d(21)
        CALL INA24(1,imate,ss,tt,rr,ll,plotv,nplotv,lint(1),iptyp,d)
        nh1 = nh1 + nhis*lintg
c....For material forces
        nh4 = lsnmtg*lintg
c....LS parameter for Enhanced formulation
        d(10) = 1.d0

c----------------------------------------
c....nr = 2: prepare for gaussian loop
c----------------------------------------
      else

        if ((ieltyp .eq. 1 .and. nel .ne.  8)     .or.
     &      (ieltyp .eq. 2 .and. nel .ne. 27)     .or.
     &      (ieltyp .eq. 3 .and. nel .ne.  8))    then
          write (jfile,fmt='(''**** inconsistency in elmt24: '',/,
     &        ''**** ieltyp = '',i4,'' nel = '',i4)') ieltyp,nel
          stop '**** inp24 -(2)'
        endif

c....array address for enhanced element
c    (1) <=> sua   // (2) <=> saa // (3) <=> pa //
c    (4) <=> alpha // (5) <=> alphan

        if (ieltyp .eq. 3) then
            iadr(1) = nh2 + nhis * lintg
            iadr(2) = iadr(1) + nenh*ndf*(nel*ndf)
            iadr(3) = iadr(2) + nenh*ndf*nenh*ndf
            iadr(4) = iadr(3) + nenh*ndf
            iadr(5) = nh1 + nhis*lintg+nenh*ndf*(nel*ndf) +
     &                nenh*ndf*nenh*ndf + nenh*ndf
            np      = nenh*ndf
        else
            do 12 i = 1,5
  12        iadr(i) = nh2 + nhis*lintg
            np      = 0
        endif
c....Avoid error mesages
      nenh = max(nenh,1)
      endif

      return
      end
c*

c**********************************************************************
      SUBROUTINE SPLIT24 (ieul  ,ff    ,ffn   ,sig   ,dmat ,
     &                    nstr  ,nstrn ,
     &                    sigv  ,lrih  ,ig    ,ng,
     &                    ct21 )
c***********************************************************************
c     Split of sigh and ct11h
c     ieul = 0: LAGRANGE formulation with 2. PK stresses
c            1: EULER formulation with Kirchhoff stresses
c***********************************************************************
      implicit double precision (a-h,o-z)
      parameter (nstrh=6)
      INCLUDE 'iofile.inc'
      INCLUDE 'prlod.inc'
      dimension ff(3,3), sig(nstr),dmat(nstr,nstr)
      dimension ct21(nstrh)
c...Local arrays
      dimension cmp(nstrh,nstrh), sigp(nstrh),
     &          ffin(3,3), lrih(ng), P(nstrh,nstrh,2),
     &          sigig(nstrh), cmig(nstrh,nstrh),
     &          rCG(3,3), dpdC(nstrh), ffn(3,3),
     &          rCGinv(3,3),  rCGinv_mat(nstrh),
     &          unit(nstrh),   unitC(nstrh,nstrh)

c...Num dif
      dimension rCG_mat(nstrh),rCG_math(nstrh),
     &          unitC_first(nstrh,nstrh),
     &          unitCh(nstrh,nstrh),
     &          unitChs(nstrh,nstrh),
     &          rCGinv_mats(nstrh),
     &          rCGinv_math(nstrh)
c...Hamdoun
      dimension    rCGin(3,3), Cin(nstrh),ctin(3,3,3,3),
     &            rCGv(nstrh),unitc2(nstrh,nstrh),sigh2(nstrh),
     &            dpind(3,3), dpvoig(nstrh),ctan(3,3,3,3)


      data d1,d2,d3,d6/1.d0,2.d0,3.d0,6.d0/

      if (ng .gt. 1 ) then

c...(A) Lagrange
      if (ieul .eq. 0) then

c.......Mit  Push-forward
          itest = 0
          if (itest .eq. 11) then   ! funktioniert nicht


c...Projection tensors
            Call PZEROD(P,nstrh*nstrh*2) ! Projection tensor
c.....ig= 2: Volumetric  projection
            do i = 1,3
            do j = 1,3
               P(i,j,2) = P(i,j,2) + 1.d0/3.d0
            enddo
            enddo

c.....ig = 1: Deviatoric  projection
            do i = 1,3
            do j = 1,3
             fact = 0.d0
                if (i.eq.j) fact = 1.d0
                P(i,j,1) = fact - P(i,j,2)
            enddo
            enddo
            do i = 3+1,nstrh
               P(i,i,1) = 1.d0
            enddo

            Call PZEROD(sigp,nstrh)
            Call PZEROD(ffin,3*3)
            Call PZEROD(cmp,nstrh*nstrh)
            CALL C3INVMOD (ff,ffin)

            Call FBPULL1  (sig,sigp,ff,nstrn)
            CALL FBPULL42 (dmat,cmp,ff,nstrn)

c...Project stress and tangent
            Call PZEROD(sigig,nstrh)
            Call PZEROD(cmig ,nstrh*nstrh)

            CALL MUL001 (P(1,1,ig),sigp,sigig, nstrh,nstrh,1    ,0)
            CALL MUL001 (P(1,1,ig),cmp ,cmig , nstrh,nstrh,nstrh,0)
cc          CALL MUL01  (P(1,1,ig),sigp,nstrh,nstrh,1,sigig)

C..... Pull back of projected stress and tangent
            Call FBPULL1  (sigig,sig ,ffin,nstrn)
            CALL FBPULL42 (cmig ,dmat,ffin,nstrn)

          else if (itest .eq. 1) then   ! test 1
            Call PZEROD(unit,nstrh)
            Call PZEROD(dpdC,nstrh)
            Call PZEROD(sig,nstrh)
            Call PZEROD(dmat,nstrh*nstrh)
cc          CALL C3INVMOD (ff,ffin)
            CALL FBMUL02(ff,ff,3,3,3,rCG,nstrn)
c....Pressure
            pr = 0.d0
            do i = 1,3
               pr = pr + rCG(i,i)/3.d0  ! trace(C)/3.d0
               unit(i) = 1.d0
            enddo

            do i = 1,3
               sig(i) = pr*unit(i)
            enddo

c            stop'itest = 1 RM'


          else if (itest .eq. 2) then   ! test 2

            Call PZEROD(unit,nstrh)
            Call PZEROD(dpdC,nstrh)

cc          Call COP001 (sigh,nstrh,1,sigp)
cc          CALL COP001 (ct11h,nstrh,nstrn,cmp)

            do i = 1,3
                unit(i) = 1.d0
            enddo

c....Pressure  and its derivative
            pr = FBDOT(sig,unit,nstrn)/3.d0

            CALL FBMUL03  (dmat,unit,nstrh,nstrh,1,dpdC,nstrn)
            fak = 1.d0/6.d0
            CALL MUL201   (dpdC,dpdC,fak,nstrn,1)

            Call PZEROD(sig,nstrh)
            Call PZEROD(dmat,nstrh*nstrh)

            do i = 1,3
              sig(i) = pr*unit(i)
              do j = 1,nstrh
                   dmat(i,j) = 2.d0*unit(i)*dpdC(j)
            enddo
            enddo

cc          CALL C3INVMOD (ff,ffin)
cc          CALL FBMUL02(ff,ff,3,3,3,rCG,nstrn)


          else if (itest .eq. 3) then   ! test 3

ccccccccccccccccccccccccccc

            Call PZEROD(unit,nstrh)
            Call PZEROD(dpdC,nstrh)
            Call PZEROD(sig,nstrh)
            Call PZEROD(dmat,nstrh*nstrh)
            CALL C3INVMOD (ff,ffin)
            CALL FBMUL02(ff,ff,3,3,3,rCG,nstrn)
            icheck = 1
            CALL C3INV  (rCG,rcGinv,detC,icheck,nstrh)
            CALL FBUMSP1(rCGinv,rCGinv_mat,nstrh)
            CALL UNITC24 (rCGinv,rCGinv,unitC,0.5d0,nstrh,1)

c...Aufgabe an Hamdoun: Bestimmen Sie dmat !!

            do i = 1,nstrh
              sig(i) = rCGinv_mat(i)
              do j = 1,nstrh
                   dmat(i,j) = -2.d0*unitC(i,j)
            enddo
            enddo

c....Numerical differentiation of dC^{-1}/dC
cc          CALL NUMDEF22 (rCG,nstrn,jfile)

          else if (itest .eq. 4) then   ! test 4

            Call PZEROD(unit,nstrh)
            Call PZEROD(dpdC,nstrh)

            CALL C3INVMOD (ff,ffin)
            CALL FBMUL03(ff,ff,3,3,3,rCG,nstrn)
            CALL FBUMSP1(rCG,rCG_mat,nstrh)

c....Pressure and its derivative

            pr = FBDOT(sig,rCG_mat,nstrn)/3.d0

            do j = 4,nstrn
               rCG_mat(j) = rCG_mat(j)*2.d0
            enddo
            CALL FBMUL03  (dmat,rCG_mat,nstrn,nstrn,1,dpdC,nstrn)

            do j = 1,nstrh
               dpdC(j) = dpdC(j)/6.d0
               dpdC(j) = dpdC(j) + sig(j)/3.d0
            enddo

            do i = 1,3
                unit(i) = 1.d0
            enddo

            Call PZEROD(sig,nstrh)
            Call PZEROD(dmat,nstrh*nstrh)

            do i = 1,nstrn
               sig(i)    = pr*unit(i)
            do j = 1,nstrn
               dmat(i,j) = 2.d0*unit(i)*dpdC(j)
            enddo
            enddo
             ap=3

          else if (itest .eq. 0 .or. itest .eq. 5) then   ! test 5

            Call PZEROD(unit,nstrh)
            Call PZEROD(dpdC,nstrh)

            CALL C3INVMOD (ff,ffin)
            CALL FBMUL03(ff,ff,3,3,3,rCG,nstrn)
            CALL FBUMSP1(rCG,rCG_mat,nstrh)

c....Pressure in convected (material) representation and its derivative

            pr = FBDOT(sig,rCG_mat,nstrn)/3.d0
c....split of tangent Ct21
            pr2 = FBDOT(ct21,rCG_mat,nstrn)/3.d0

            do j = 4,nstrn  ! Trick !
               rCG_mat(j) = rCG_mat(j)*2.d0
            enddo
            CALL FBMUL03  (dmat,rCG_mat,nstrn,nstrn,1,dpdC,nstrn)

c in index
c            CALL PZEROD (ctan,3*3*3*3)
c            CALL PZEROD(dpind,3*3)
c            CALL PZEROD(dpvoig,nstrh)
c            CALL FBUMSP41 (1,dmat,ctan,6)
c            CALL PZEROD(dpdC,6)
c           DO k=1,3
c           DO l=1,3
c            dpind(k,l)= 0.d0
c            DO i=1,3
c            DO j=1,3
c             dpind(k,l)= dpind(k,l)+rCG(i,j)*ctan(i,j,k,l)
c            ENDDO
c            ENDDO
c            ENDDO
c            ENDDO

c            CALL FBUMSP5(dpvoig,dpind,6)
c
c            DO i=1,6
c           dpdC(i)= dpdC(i)+dpvoig(i)
c            ENDDO
c             a=3

            do j = 1,nstrh
               dpdC(j) = dpdC(j)/6.d0
               dpdC(j) = dpdC(j) + sig(j)/3.d0
            enddo

            do i = 1,3
                unit(i) = 1.d0
            enddo

c....Inverse of rCG and neg. fourth order unit tensor (Simo, p. 362)
            icheck = 1
            CALL C3INV  (rCG,rcGinv,detC,icheck,nstrh)
            CALL FBUMSP1(rCGinv,rCGinv_mat,nstrh)
            CALL UNITC24 (rCGinv,rCGinv,unitC,0.5d0,nstrh,1)

c....Volumetric stress and its tangent
            ab=3
            if (ig .eq. 2 .or. itest .eq. 5) then
              Call PZEROD(sig,nstrh)
              Call PZEROD(ct21,nstrh)
              Call PZEROD(dmat,nstrh*nstrh)
              do i = 1,nstrn
                  sig(i)    = pr*rCGinv_mat(i)
                  ct21(i)    = pr2*rCGinv_mat(i)
              do j = 1,nstrn
                  dmat(i,j) = 2.d0*rCGinv_mat(i)*dpdC(j)
     &                        -2.d0*pr*unitC(i,j)
              enddo
              enddo
              bbb=3
c....Deviatoric  stress and its tangent
            else if (ig .eq. 1) then
              do i = 1,nstrn
                  sig(i)    = sig(i) - pr*rCGinv_mat(i)
                  ct21(i)    = ct21(i) - pr2*rCGinv_mat(i)
              do j = 1,nstrn
                  dmat(i,j) =  dmat(i,j)
     &                        - 2.d0*rCGinv_mat(i)*dpdC(j)
     &                        + 2.d0*pr*unitC(i,j)
              enddo
              enddo
            endif
              aaa=3

            elseif (itest .eq. 6) then

            Call PZEROD(unit,nstrh)
            Call PZEROD(sig,nstrh)
            Call PZEROD(dmat,nstrh*nstrh)
            CALL FBMUL03(ff,ff,3,3,3,rCG,nstrn)
            CALL FBUMSP1(rCG,rCG_mat,nstrh)
c            Call PZEROD (ctan,3*3*3*3)

             do i=1,3
              unit(i)= 1.d0
             enddo

             Do i=1,3
             DO j=1,3
             Do k=1,3
             Do l=1,3
             if(i .eq. k .and. j .eq. l) then
             ctan(i,j,k,l)= 2
             endif
             Enddo
             Enddo
             Enddo
             enddo

             CALL FBUMSP41 (2,dmat,ctan,6)

            do i = 1,nstrh
             sig(i)= rCG_mat(i)
c             do j= 1,nstrh
c             dmat(i,j)= 2.d0*unit(i)*unit(j)
c             enddo
             enddo

              endif

          else ! ohne push-forward

            Call COP001   (sig,nstrh,1,sigp)
            CALL COP001   (dmat,nstrh,nstrn,cmp)

c...Project stress and tangent
            Call PZEROD(sigig,nstrh)
            Call PZEROD(cmig ,nstrh*nstrh)

            CALL MUL001 (P(1,1,ig),sigp,sig , nstrh,nstrh,1    ,0)
            CALL MUL001 (P(1,1,ig),cmp ,dmat, nstrh,nstrh,nstrh,0)

          endif

c...(B) Euler
      else if (ieul .eq. 1) then
         stop '**** SPLIT24: Euler not implemented'
      endif


c...Rearrange for 2d-implementation (Umspeichern)

c      CALL FBUMSP3(ct11h,ct11,4,nstr,2)
c      CALL FBUMSP2(sig,sig,4,nstr)

      return
      end



c***
      SUBROUTINE UNITC24 (a,b,c,fak,nc,ini)
c....Second Order Unittensor
c....na = 4: 2-d Probleme
c
      implicit double precision (a-h,o-z)
      dimension a(3,3), b(3,3), c(nc,nc)
      dimension cvo(6,6), cin(3,3,3,3)
      if (ini .gt. 0)   CALL PZEROD(c,nc*nc)
      if (nc .eq. 6)   then
          c(1,1) = c(1,1) + fak*a(1,1)*b(1,1)
     &                    + fak*a(1,1)*b(1,1)
          c(1,2) = c(1,2) + fak*a(1,2)*b(1,2)
     &                    + fak*a(1,2)*b(1,2)
          c(1,3) = c(1,3) + fak*a(1,3)*b(1,3)
     &                    + fak*a(1,3)*b(1,3)
          c(1,4) = c(1,4) + fak*a(1,1)*b(1,2)
     &                    + fak*a(1,2)*b(1,1)
          c(1,6) = c(1,6) + fak*a(1,1)*b(1,3)
     &                    + fak*a(1,3)*b(1,1)
          c(1,5) = c(1,5) + fak*a(1,2)*b(1,3)
     &                    + fak*a(1,3)*b(1,2)


          c(2,1) = c(2,1) + fak*a(2,1)*b(2,1)
     &                    + fak*a(2,1)*b(2,1)
          c(2,2) = c(2,2) + fak*a(2,2)*b(2,2)
     &                    + fak*a(2,2)*b(2,2)
          c(2,3) = c(2,3) + fak*a(2,3)*b(2,3)
     &                    + fak*a(2,3)*b(2,3)
          c(2,4) = c(2,4) + fak*a(2,1)*b(2,2)
     &                    + fak*a(2,2)*b(2,1)
          c(2,6) = c(2,6) + fak*a(2,1)*b(2,3)
     &                    + fak*a(2,3)*b(2,1)
          c(2,5) = c(2,5) + fak*a(2,2)*b(2,3)
     &                    + fak*a(2,3)*b(2,2)

          c(3,1) = c(3,1) + fak*a(3,1)*b(3,1)
     &                    + fak*a(3,1)*b(3,1)
          c(3,2) = c(3,2) + fak*a(3,2)*b(3,2)
     &                    + fak*a(3,2)*b(3,2)
          c(3,3) = c(3,3) + fak*a(3,3)*b(3,3)
     &                    + fak*a(3,3)*b(3,3)
          c(3,4) = c(3,4) + fak*a(3,1)*b(3,2)
     &                    + fak*a(3,2)*b(3,1)
          c(3,6) = c(3,6) + fak*a(3,1)*b(3,3)
     &                    + fak*a(3,3)*b(3,1)
          c(3,5) = c(3,5) + fak*a(3,2)*b(3,3)
     &                    + fak*a(3,3)*b(3,2)

          c(4,1) = c(4,1) + fak*a(1,1)*b(2,1)
     &                    + fak*a(1,1)*b(2,1)
          c(4,2) = c(4,2) + fak*a(1,2)*b(2,2)
     &                    + fak*a(1,2)*b(2,2)
          c(4,3) = c(4,3) + fak*a(1,3)*b(2,3)
     &                    + fak*a(1,3)*b(2,3)
          c(4,4) = c(4,4) + fak*a(1,1)*b(2,2)
     &                    + fak*a(1,2)*b(2,1)
          c(4,6) = c(4,6) + fak*a(1,1)*b(2,3)
     &                    + fak*a(1,3)*b(2,1)
          c(4,5) = c(4,5) + fak*a(1,2)*b(2,3)
     &                    + fak*a(1,3)*b(2,2)

          c(6,1) = c(6,1) + fak*a(1,1)*b(3,1)
     &                    + fak*a(1,1)*b(3,1)
          c(6,2) = c(6,2) + fak*a(1,2)*b(3,2)
     &                    + fak*a(1,2)*b(3,2)
          c(6,3) = c(6,3) + fak*a(1,3)*b(3,3)
     &                    + fak*a(1,3)*b(3,3)
          c(6,4) = c(6,4) + fak*a(1,1)*b(3,2)
     &                    + fak*a(1,2)*b(3,1)
          c(6,6) = c(6,6) + fak*a(1,1)*b(3,3)
     &                    + fak*a(1,3)*b(3,1)
          c(6,5) = c(6,5) + fak*a(1,2)*b(3,3)
     &                    + fak*a(1,3)*b(3,2)


          c(5,1) = c(5,1) + fak*a(2,1)*b(3,1)
     &                    + fak*a(2,1)*b(3,1)
          c(5,2) = c(5,2) + fak*a(2,2)*b(3,2)
     &                    + fak*a(2,2)*b(3,2)
          c(5,3) = c(5,3) + fak*a(2,3)*b(3,3)
     &                    + fak*a(2,3)*b(3,3)
          c(5,4) = c(5,4) + fak*a(2,1)*b(3,2)
     &                    + fak*a(2,2)*b(3,1)
          c(5,6) = c(5,6) + fak*a(2,1)*b(3,3)
     &                    + fak*a(2,3)*b(3,1)
          c(5,5) = c(5,5) + fak*a(2,2)*b(3,3)
     &                    + fak*a(2,3)*b(3,2)
      else
           stop '***** UNITC24'
      endif
c      CALL PZEROD(cvo,6*6)
c      CALL PZEROD(cin,3*3*3*3)
c      Do i=1,3
c       Do j=1,3
c        Do k=1,3
c         Do l=1,3
c      cin(i,j,k,l)= cin(i,j,k,l)+fak*(a(i,k)*b(j,l)
c     &                  + a(i,l)*b(j,k))
c         Enddo
c        Enddo
c       Enddo
c      Enddo

c      CALL FBUMSP41 (2,cvo,cin,6)
c     aaa=3
      return
      end

c**********************************************************************
      SUBROUTINE MICRO24  (d, thta ,gradev  ,nstr ,
     &                    nstrn ,plotv ,nplotv,beta,
     &                    fmic ,ct42 ,
     &                    smic ,ct41  ,fmic2 ,nmicf,
     &                    hardmic, ct32)
c***********************************************************************
c     determine state variables and tangent modulus for micro problem
c***********************************************************************
      implicit double precision (a-h,o-z)
      parameter (nstrfh = 2)
      INCLUDE 'iofile.inc'
      INCLUDE 'prlod.inc'
      dimension d(*),ct41(3,3), plotv(nplotv)
      dimension smic(3),fmic2(nmicf+4),gradev(3),
     &          ct32(nstr)

c...npvpf5 von fbmatl heranholen
      npvpf5h = int(d(70))
c...Internal scale factor
c...  xtinc=l, beta= zet(anand), hardmic= h_tild
      xintsc  = d(14)
      beta    = d(15)
      hardmic = d(16)

c...Tangent C^41
      CALL PZEROD (ct41,3*3)
      ct41(1,1) = xintsc
      ct41(2,2) = xintsc
      ct41(3,3) = xintsc

cc  Hamdoun
      smic(1) =  ct41(1,1)*gradev(1)!  + ct41(1,2)*gradev(2)
      smic(2) =  ct41(2,2)*gradev(2)!  + ct41(2,1)*gradev(1)
      smic(3) =  ct41(3,3)*gradev(3)!  + ct41(2,2)*gradev(2)

c...(b) plot micro stresses and ev_tilde
      plotv(npvpf5h+1) = smic(1)
      plotv(npvpf5h+2) = smic(2)
      plotv(npvpf5h+3) = smic(3)
      plotv(npvpf5h+4) = thta

c....Micro force
cc  Hamdoun
      fmic  =( thta- fmic2(1))*hardmic
cc    aac= fmic2(2)-thta
      ct42 = fmic2(5)

      DO i=1,6
      ct32(i)= ct32(i)
      ENDDO



      return
      end


c **********************************************************************
      SUBROUTINE ELMP24 (d,ul,xl,ix,tl,s,p,ndf,ndm,nst,isw,
     &                   kpar,npar,dkv,npar_act)
c **********************************************************************
c     Partner routine of ELMT24 for parameteridentification
c       (c) R. Mahnken                               May. 09,22
c       Last modified:                               May. 09,22
c***********************************************************************
c     isw = 1: determine seize array
c **********************************************************************
      implicit double precision (a-h,o-z)
C      character*4 o,head

      parameter (mpar=12,ndofm =11,nstrh=6,nplotv=30,ndfh=10,ndmh=3)
      parameter (nmicf = 1)  ! Number of micro forces
      INCLUDE 'bdata.inc'
      INCLUDE 'plotf'
      common /cdata/  numnp,numel,nummat,nen,neq,ipr
      common /eldata/ dm,n,ma,mct,iel,nel
      INCLUDE 'iofile.inc'
      common /strnum/ istv
      INCLUDE 'prlod.inc'
      INCLUDE 'hdata.inc'
      INCLUDE 'h.inc'
      save /cdata/,/eldata/,/strnum/
      dimension xl(ndm,*),tl(*),ix(*),d(*),ul(ndf,*),s(nst*nst),p(nst)
      dimension xj0(ndfh,ndfh),ss(9),tt(9),rr(9),wg(9),
     &          ff(3,3),ffn(3,3),
     &          dmat(nstrh*nstrh) ,sig(nstrh),shp(ndmh+1,12),
     &          b(nstrh*ndfh*ndofm),iadr(10),
     &          pt(ndfh*ndofm),smt(ndfh*ndofm*ndfh*ndofm),plotv(nplotv),
     &          xu(ndfh*ndmh),xun(ndfh*ndmh),xunn(ndfh*ndmh),
     &          coordgp(3),volforc(3),sigmat(3,3), timef(2), 
     &          energy(10)
      dimension ndfv(5),nstrv(3),nnodv(5),indp(5),partem(10),   
     &          var(ndfh),varn(ndfh), uln(ndfh*2*24), verbskn(1000),
     &          fmic2(nmicf+4),ct21(nmicf*nstrh),ct32(nmicf*nstrh),
     &          ct41(3,3), lrih(2), lint(2), gradev(ndmh),smic(3)
      dimension kpar(*),dkv(*)


c....goto correct array processor
      goto (1,2,2,2,2,2,2,2), isw

c----------------------------------------------------------------
c....isw=1: input element data and material properties
c----------------------------------------------------------------

   1  continue

      if (npar_act .gt. mpar)  then
        write(jfile,fmt='('' **** elmp24: npar_act = '',i4,
     &                    '' gt. mpar = '',i4)') npar_act,mpar
        stop'**** elmp24-1'
      endif
c.....avoid error message in inp24
      ieltyp = int(d(2))
      if (ieltyp .eq. 1)    nel = 8
cc      if (ieltyp .eq. 2)    nel = 9
cc      if (ieltyp .eq. 3)    nel = 4
cc      if (ieltyp .eq. 4)    nel = 8

      nst = 32

      CALL INP24 (2,d,imate,lrih,ieltyp,ss,tt,rr,wg,incr,ndofl,
     &  nh1,nh2,iadr,nhis,plotv,nplotv,ndf,lint,ieul,nenh,iptyp,nhis3,
     &  nstr,nstrn,ifail,nq,nh4,lsnmtg,npar, 
     &  ndfv,nstrv,nnodv,ndm,ndfg,nst,indp,partem,icoup,nhisT,nhisM,
     &  ng)

c...Sonderfall Set-Hill, 13.05.22, 
c...  wird zweimal von paid_mat aufgerufen, beim ersten Mal ist npar = 0
      imate = d(4)
      if (imate .eq. 18 .and. npar_act .eq. 0) then 
cc      if (imate .eq. 18) then 
        read (ifile,*) itypeh, xmh
      endif


      nh3 = 0 ! nur fuer simplex

      return


   2  continue

      stop '**** elmp24: only isw = 1 possible'

      return
      end


