!======================================================================
      Module state_matrix                                 ! LPM-STATES
!======================================================================
!     Fast calculation of the Hamiltonian matrix between jj atomic
!     states, used in State_energies (added by LPM, not in the original
!     code). It gives the same matrix as the original scheme
!     (coef_2conf_jj -> rk4_data -> radial integrals), but:
!
!     - shells closed in all states are not included in determinants:
!       they give a constant (E_core) and one-electron integrals (heff);
!     - states with the same configuration share the same determinants,
!       H(ic,jc) = SUM_d1,d2  C(ic,d1) <d1|H|d2> C(jc,d2),
!       with <d1|H|d2> obtained only once from the Slater-Condon rules;
!     - configurations which differ by more than 2 electrons are skipped;
!     - determinants are bit strings, so the comparison is fast;
!     - radial integrals are calculated once, when first needed, from the
!       potentials y^k(a,c), which are also calculated only once.
!
!     Orbital pointers are ones in module DF_orbitals.
!     Moments j,m,J,M are in 2J-representation.
!
!     Calls: DET_sh_jq, DETC_jq, Ndets_jq, Jterm, Clebsh2, mj_value,
!            Cjkj, Z_3j2, Vp_dhl, SMU, density, convol, convol_sk
!----------------------------------------------------------------------
      Implicit none
      Private
      Public :: State_matrix_init, State_matrix_block, State_matrix_free

      Integer, parameter :: ib = selected_int_kind(18)
      Integer, parameter :: mblock = 64     ! number of d2 treated at once

      Type rvec
       Real(8), allocatable :: v(:)
      End Type rvec

! ... potentials:  ypot(ac,k) - Coulomb,  spot(ac,v) - Breit

      Type(rvec), allocatable :: ypot(:,:), spot(:,:)

! ... two-electron integrals for open shells, V^k(a,b;c,d):
! ... ivc(acbd),ivb(ac,bd) -> position of the first value in array val,
! ... 0 - not calculated yet

      Integer, allocatable :: ivc(:), ivb(:,:)
      Real(8), allocatable :: val(:)
      Integer :: nval = 0

! ... one-electron integrals including closed shells

      Real(8), allocatable :: heff(:,:,:)
      Logical, allocatable :: doneh(:,:)
      Real(8) :: E_core(2)

! ... shells which are closed in all states, and open ones:

      Integer :: norb, nclosed, nopen, nw, kmx, mb
      Integer, allocatable :: iclosed(:), iopen(:), ipo(:)

! ... spin-orbitals: position in the bit string, orbital, (j,m)-type

      Integer :: nso
      Integer, allocatable :: ibase(:), iorb(:), jmt(:), mso(:)
      Real(8), allocatable :: g1(:,:,:), g2(:,:,:)

! ... configurations (states with the same shells and occupations):

      Type conf_type
       Integer :: nc = 0                    ! number of states
       Integer :: nd = 0                    ! number of determinants
       Integer, allocatable :: q(:)         ! occupations
       Integer, allocatable :: is(:)        ! pointers on states
       Integer(ib), allocatable :: det(:,:) ! determinants
       Real(8), allocatable :: C(:,:)       ! expansions, C(state,det)
      End Type conf_type

      Contains

!======================================================================
      Subroutine State_matrix_init(n,mbreit,nconf,msh,noc,ipc,iqc)
!======================================================================
!     n - number of orbitals;  noc,ipc,iqc - shells in all states
!----------------------------------------------------------------------
      Use DF_orbitals, only: jbs,lbs
      Use DBS_grid,    only: ns,ks

      Integer, intent(in) :: n,mbreit,nconf,msh, &
                             noc(nconf),ipc(msh,nconf),iqc(msh,nconf)
      Integer :: i,j,k,m,ic, j1,m1,j2,m2, i1,i2, q(n), jm, nt
      Real(8) :: C
      Logical :: cl(n)
      Integer, external :: mj_value
      Real(8), external :: Z_3j2, Cjkj

      Call State_matrix_free

      norb = n; mb = 1; if(mbreit.gt.0) mb = 2

! ... find shells closed in all states:

      cl = .true.;  jm = 0;  m1 = 0
      Do ic = 1,nconf
       q = 0
       Do i = 1,noc(ic);  j=ipc(i,ic)
        if(j.eq.0) Stop 'State_matrix: unknown orbital in the c-file'
        q(j) = q(j) + iqc(i,ic)
       End do
       cl = cl .and. q(1:n).eq.jbs(1:n)+1
      End do

      nclosed = count(cl); nopen = n - nclosed
      Allocate(iclosed(nclosed),iopen(nopen),ipo(n))
      i1=0; i2=0; ipo=0
      Do i = 1,n
       if(cl(i)) then; i1=i1+1; iclosed(i1)=i
       else;           i2=i2+1; iopen(i2)=i; ipo(i)=i2; end if
      End do

      jm  = maxval(jbs(1:n))
      kmx = jm

! ... spin-orbitals:

      nso = sum(jbs(iopen)+1);  nw = max(1,(nso+63)/64)
      Allocate(ibase(nopen),iorb(nso),jmt(nso),mso(nso))
      k = 0
      Do i = 1,nopen; ibase(i) = k; j = jbs(iopen(i))
       Do m = 1,j+1
        k = k + 1; iorb(k)=i; mso(k)=mj_value(m); jmt(k)=itype(j,m)
       End do
      End do

! ... angular factors for two-electron matrix elements, see routine me_jj:

      nt = itype(jm,jm+1)
      Allocate(g1(0:kmx,nt,nt),g2(0:kmx,nt,nt)); g1=0.d0; g2=0.d0
      Do j1=1,jm,2; Do i1=1,j1+1; m1=mj_value(i1)
      Do j2=1,jm,2; Do i2=1,j2+1; m2=mj_value(i2)
       Do k = iabs(j1-j2)/2,(j1+j2)/2
        if(iabs(m1-m2).gt.k+k) Cycle
        C = Z_3j2(j1,-m1,k+k,m1-m2,j2,m2) * Cjkj(j1,k,j2)
        if(mod(j1-m1,4).ne.0) C = -C
        g2(k,itype(j1,i1),itype(j2,i2)) = C
        if(mod(m1-m2,4).ne.0) C = -C
        g1(k,itype(j1,i1),itype(j2,i2)) = C
       End do
      End do; End do
      End do; End do

! ... tables for radial integrals:

      Allocate(ypot(n*(n+1)/2,0:kmx))
      m = nopen*(nopen+1)/2;  Allocate(ivc(m*(m+1)/2)); ivc = 0
      if(mb.eq.2) then
       Allocate(spot(n*n,0:kmx+1))
       Allocate(ivb(nopen*nopen,nopen*nopen)); ivb = 0
       Call alloc_DBS_sk_integrals(ns,ks,0,kmx+1,1)
      end if
      Allocate(val(10000)); nval = 0

! ... contribution of closed shells:

      Allocate(heff(mb,n,n),doneh(n,n)); doneh=.false.
      E_core = 0.d0
      Do i1 = 1,nclosed; i=iclosed(i1)
       Call Def_heff(i,i)
       E_core(1:mb) = E_core(1:mb) + 0.5d0*(jbs(i)+1)*heff(1:mb,i,i)
       E_core(1) = E_core(1) + 0.5d0*(jbs(i)+1)*h1(i,i)
      End do

      End Subroutine State_matrix_init


!======================================================================
      Subroutine State_matrix_free
!======================================================================
      if(allocated(ypot)) Deallocate(ypot)
      if(allocated(spot)) then
       Deallocate(spot); Call dealloc_DBS_sk_integrals
      end if
      if(allocated(ivc )) Deallocate(ivc)
      if(allocated(ivb )) Deallocate(ivb)
      if(allocated(val )) Deallocate(val)
      if(allocated(heff)) Deallocate(heff,doneh)
      if(allocated(iclosed)) Deallocate(iclosed,iopen,ipo)
      if(allocated(ibase)) Deallocate(ibase,iorb,jmt,mso)
      if(allocated(g1  )) Deallocate(g1,g2)
      End Subroutine State_matrix_free


!======================================================================
      Integer Function itype(j,m)
!======================================================================
!     pointer on the (j,m) pair;  m - position of m in the shell
!----------------------------------------------------------------------
      Integer, intent(in) :: j,m
      itype = (j*j-1)/4 + m
      End Function itype


!======================================================================
      Real(8) Function h1(a,b)
!======================================================================
!     one-electron integral
!----------------------------------------------------------------------
      Use DF_orbitals, only: p,kbs
      Use hf_energy,   only: valueI
      Integer, intent(in) :: a,b
      Real(8), external :: Vp_dhl
      if(a.eq.b) then
       h1 = valueI(a)
      else
       h1 = Vp_dhl(kbs(a),p(1,1,a),kbs(b),p(1,1,b))
      end if
      End Function h1


!======================================================================
      Subroutine Def_heff(a,b)
!======================================================================
!     one-electron integral with the interaction with closed shells
!     (same coefficients as in av_energy_coef)
!----------------------------------------------------------------------
      Use DF_orbitals, only: jbs,kbs
      Integer, intent(in) :: a,b
      Integer :: i,c,k
      Real(8) :: S(2),V(2),x
      Real(8), external :: Cjkj

      S = 0.d0
      if(kbs(a).eq.kbs(b)) then
       S(1) = h1(a,b)
       Do i = 1,nclosed; c = iclosed(i)
        S(1) = S(1) + (jbs(c)+1)*Rk(c,a,c,b,0)
        Do k = iabs(jbs(a)-jbs(c))/2,(jbs(a)+jbs(c))/2
         x = Cjkj(jbs(c),k,jbs(a))**2/(jbs(a)+1)
         V = 0.d0
         V(1) = Rk(c,a,b,c,k); if(mb.eq.2) V(2) = Bk(c,a,b,c,k)
         S = S - x*V
        End do
       End do
      end if
      heff(1:mb,a,b) = S(1:mb);  heff(1:mb,b,a) = S(1:mb)
      doneh(a,b)=.true.; doneh(b,a)=.true.

      End Subroutine Def_heff


!======================================================================
      Real(8) Function Rk(a,b,c,d,k)
!======================================================================
!     Coulomb integral R^k(a,b;c,d), same as hf_rk but the potential
!     is saved for the further use.  Zero if parity is wrong.
!----------------------------------------------------------------------
      Use DBS_grid,    only: ns,ks
      Use DF_orbitals, only: p,lbs
      Integer, intent(in) :: a,b,c,d,k
      Integer :: ac,bd,i,j
      Real(8) :: dens(ns*ks,2)

      Rk = 0.d0
      if(mod(k+lbs(a)+lbs(c),2).ne.0) Return
      if(mod(k+lbs(b)+lbs(d),2).ne.0) Return

      ac = isym(a,c); bd = isym(b,d); i=b; j=d
      if(.not.allocated(ypot(ac,k)%v)) then
       if(allocated(ypot(bd,k)%v)) then
        ac = bd; i=a; j=c
       else
        Call Def_ypot(a,c,k,ac)
       end if
      end if

      Call density(ns,ks,dens(1,1),p(1,1,i),p(1,1,j),'s')
      Call density(ns,ks,dens(1,2),p(1,2,i),p(1,2,j),'s')
      Rk = sum(ypot(ac,k)%v(1:ns*ks)*dens(:,1)) + &
           sum(ypot(ac,k)%v(ns*ks+1:2*ns*ks)*dens(:,2))

      End Function Rk


!======================================================================
      Subroutine Def_ypot(a,c,k,ac)
!======================================================================
!     B-spline representation of potential y^k(a,c)
!----------------------------------------------------------------------
      Use DBS_grid,    only: ns,ks
      Use DF_orbitals, only: p
      Integer, intent(in) :: a,c,k,ac
      Real(8) :: pp(ns,ks),qq(ns,ks),conv(ns,ks),y(ns,ks,2)
      Integer :: i

      Call density(ns,ks,pp,p(1,1,a),p(1,1,c),'s')
      Call density(ns,ks,qq,p(1,2,a),p(1,2,c),'s')

      Call mrk_pppp(k); Call convol(ns,ks,conv,pp,2,'s','s'); y(:,:,1)=conv
      Call mrk_qpqp(k); Call convol(ns,ks,conv,qq,2,'s','s'); y(:,:,1)=y(:,:,1)+conv
      Call mrk_qqqq(k); Call convol(ns,ks,conv,qq,2,'s','s'); y(:,:,2)=conv
      Call mrk_pqpq(k); Call convol(ns,ks,conv,pp,2,'s','s'); y(:,:,2)=y(:,:,2)+conv
      Do i = 2,ks; y(ns-i+2:ns,i,:) = 0.d0; End do

      Allocate(ypot(ac,k)%v(2*ns*ks))
      ypot(ac,k)%v = reshape(y,(/2*ns*ks/))

      End Subroutine Def_ypot


!======================================================================
      Real(8) Function Bk(a,b,c,d,k)
!======================================================================
!     Breit contribution which accompanies the integral R^k(a,b;c,d)
!----------------------------------------------------------------------
      Use DF_orbitals, only: kbs
      Integer, intent(in) :: a,b,c,d,k
      Integer :: v
      Real(8) :: S(8)
      Real(8), external :: SMU

      Bk = 0.d0
      Do v = k-1,k+1
       if(v.lt.0) Cycle
       if(SMU(kbs(a),kbs(b),kbs(c),kbs(d),k,v,S).eq.0.d0) Cycle
       Bk = Bk + S(1)*Sk(a,b,c,d,v) + S(2)*Sk(b,a,d,c,v) &
               + S(3)*Sk(c,d,a,b,v) + S(4)*Sk(d,c,b,a,v) &
               + S(5)*Sk(a,d,c,b,v) + S(6)*Sk(d,a,b,c,v) &
               + S(7)*Sk(c,b,a,d,v) + S(8)*Sk(b,c,d,a,v)
      End do

      End Function Bk


!======================================================================
      Real(8) Function Sk(a,b,c,d,v)
!======================================================================
!     integral S^v(a,b;c,d), same as sk_ppqq but the convolution
!     is saved for the further use
!----------------------------------------------------------------------
      Use DBS_grid,         only: ns,ks
      Use DF_orbitals,      only: p
      Use DBS_sk_integrals, only: rkb
      Integer, intent(in) :: a,b,c,d,v
      Integer :: ac,i,j,ii,jj,imin,imax,jmin,jmax
      Real(8) :: dens(ns,2*ks-1), y(ns,2*ks-1), x

      ac = (c-1)*norb + a
      if(.not.allocated(spot(ac,v)%v)) then
       Call msk_ppqq(v)
       Call density(ns,ks,dens,p(1,1,a),p(1,2,c),'n')
       y = 0.d0
       Do jj = 1,2*ks-1; jmin=max(1,1+ks-jj); jmax=min(ns,ns+ks-jj)
       Do ii = 1,2*ks-1; imin=max(1,1+ks-ii); imax=min(ns,ns+ks-ii)
        Do j = jmin,jmax;  x = 0.d0
         ! ... integrals are zero for i > j+ks, see msk_ppqq
         Do i = imin,min(imax,j+ks);  x = x + dens(i,ii)*rkb(i,j,ii,jj); End do
         y(j,jj) = y(j,jj) + x
        End do
       End do; End do
       Allocate(spot(ac,v)%v(ns*(2*ks-1)))
       spot(ac,v)%v = reshape(y,(/ns*(2*ks-1)/))
      end if

      Call density(ns,ks,dens,p(1,1,b),p(1,2,d),'n')
      Sk = sum(reshape(dens,(/ns*(2*ks-1)/))*spot(ac,v)%v)

      End Function Sk


!======================================================================
      Integer Function isym(i,j)
!======================================================================
      Integer, intent(in) :: i,j
      isym = max(i,j); isym = isym*(isym-1)/2 + min(i,j)
      End Function isym


!======================================================================
      Subroutine Add_val(m)
!======================================================================
!     reserve place for m more integrals
!----------------------------------------------------------------------
      Integer, intent(in) :: m
      Real(8), allocatable :: x(:)
      if(nval+m.gt.size(val)) then
       Allocate(x(2*size(val)+m)); x(1:nval)=val(1:nval)
       Call move_alloc(x,val)
      end if
      End Subroutine Add_val


!======================================================================
      Subroutine Two_el(p,q,r,s,E)
!======================================================================
!     < p q | V | r s >,  without exchange, for spin-orbitals p,q,r,s
!----------------------------------------------------------------------
      Use DF_orbitals, only: jbs,lbs
      Integer, intent(in) :: p,q,r,s
      Real(8), intent(out) :: E(2)
      Integer :: a,b,c,d, oa,ob,oc,od, k,k1,k2, i,m,ii, ac,bd
      Integer :: jp,jq,jr,js

      E = 0.d0
      if(mso(p)+mso(q).ne.mso(r)+mso(s)) Return

      oa=iorb(p); ob=iorb(q); oc=iorb(r); od=iorb(s)
      a=iopen(oa); b=iopen(ob); c=iopen(oc); d=iopen(od)
      k1 = max(iabs(jbs(a)-jbs(c)),iabs(jbs(b)-jbs(d)))/2
      k2 = min(jbs(a)+jbs(c),jbs(b)+jbs(d))/2
      if(k2.lt.k1) Return
      jp=jmt(p); jq=jmt(q); jr=jmt(r); js=jmt(s)

! ... Coulomb interaction:

      if(mod(lbs(a)+lbs(c)+lbs(b)+lbs(d),2).eq.0) then
       m = isym(isym(oa,oc),isym(ob,od))
       i = k1; if(mod(k1+lbs(a)+lbs(c),2).ne.0) i = k1+1
       if(i.le.k2) then
        if(ivc(m).eq.0) then
         Call Add_val(k2-k1+1);  ii = nval
         Do k = i,k2,2; ii=ii+1; val(ii) = Rk(a,b,c,d,k); End do
         ivc(m) = nval+1;  nval = ii
        end if
        ii = ivc(m)
        Do k = i,k2,2
         E(1) = E(1) + g1(k,jp,jr)*g2(k,jq,js)*val(ii); ii=ii+1
        End do
       end if
      end if

! ... Breit interaction:

      if(mb.eq.2) then
       ac = (oc-1)*nopen+oa; bd = (od-1)*nopen+ob
       if(ivb(ac,bd).eq.0) then
        Call Add_val(k2-k1+1)
        Do k = k1,k2; val(nval+k-k1+1) = Bk(a,b,c,d,k); End do
        ivb(ac,bd) = nval+1; ivb(bd,ac) = nval+1; nval = nval+k2-k1+1
       end if
       ii = ivb(ac,bd)
       Do k = k1,k2
        E(2) = E(2) + g1(k,jp,jr)*g2(k,jq,js)*val(ii); ii=ii+1
       End do
      end if

      End Subroutine Two_el


!======================================================================
      Subroutine Two_ex(p,q,r,s,E)
!======================================================================
!     < p q | V | r s > - < p q | V | s r >
!----------------------------------------------------------------------
      Integer, intent(in) :: p,q,r,s
      Real(8), intent(out) :: E(2)
      Real(8) :: X(2)
      Call Two_el(p,q,r,s,E)
      Call Two_el(p,q,s,r,X)
      E = E - X
      End Subroutine Two_ex


!======================================================================
      Subroutine One_el(p,r,E)
!======================================================================
!     < p | h + closed shells | r >
!----------------------------------------------------------------------
      Use DF_orbitals, only: kbs
      Integer, intent(in) :: p,r
      Real(8), intent(out) :: E(2)
      Integer :: a,b
      E = 0.d0; a=iopen(iorb(p)); b=iopen(iorb(r))
      if(mso(p).ne.mso(r).or.kbs(a).ne.kbs(b)) Return
      if(.not.doneh(a,b)) Call Def_heff(a,b)
      E(1:mb) = heff(1:mb,a,b)
      End Subroutine One_el


!======================================================================
      Integer Function nbelow(d,p)
!======================================================================
!     number of electrons in determinant d before the spin-orbital p
!----------------------------------------------------------------------
      Integer(ib), intent(in) :: d(nw)
      Integer, intent(in) :: p
      Integer :: i,iw
      iw = (p-1)/64 + 1;  nbelow = 0
      Do i = 1,iw-1; nbelow = nbelow + popcnt(d(i)); End do
      i = p-1 - (iw-1)*64
      if(i.gt.0) nbelow = nbelow + popcnt(ibits(d(iw),0,i))
      End Function nbelow


!======================================================================
      Subroutine Get_bits(d,m,l)
!======================================================================
!     list of the occupied spin-orbitals
!----------------------------------------------------------------------
      Integer(ib), intent(in) :: d(nw)
      Integer, intent(out) :: m,l(*)
      Integer(ib) :: x
      Integer :: i,k
      m = 0
      Do i = 1,nw; x = d(i)
       Do While(x.ne.0_ib)
        k = trailz(x); m=m+1; l(m) = (i-1)*64+k+1; x = ibclr(x,k)
       End do
      End do
      End Subroutine Get_bits


!======================================================================
      Subroutine Det_me(d1,d2,ne,l2,E)
!======================================================================
!     matrix element between determinants which differ by <= 2 electrons
!     l2 - occupied spin-orbitals in d2
!----------------------------------------------------------------------
      Integer(ib), intent(in) :: d1(nw),d2(nw)
      Integer, intent(in) :: ne,l2(ne)
      Real(8), intent(out) :: E(2)
      Integer :: i,j,n1,n2,i1(2),i2(2)
      Real(8) :: X(2)

      Call Get_bits(iand(d1,not(d2)),n1,i1)
      Call Get_bits(iand(d2,not(d1)),n2,i2)

      E = 0.d0
      Select case(n1)
      Case(0)
       E = E_core
       Do i = 1,ne
        Call One_el(l2(i),l2(i),X); E = E + X
        Do j = i+1,ne
         Call Two_ex(l2(i),l2(j),l2(i),l2(j),X); E = E + X
        End do
       End do
       Return
      Case(1)
       Call One_el(i1(1),i2(1),E)
       Do i = 1,ne; if(l2(i).eq.i2(1)) Cycle
        Call Two_ex(i1(1),l2(i),i2(1),l2(i),X); E = E + X
       End do
       i = nbelow(d1,i1(1)) + nbelow(d2,i2(1))
      Case(2)
       Call Two_ex(i1(1),i1(2),i2(1),i2(2),E)
       i = nbelow(d1,i1(1)) + nbelow(d1,i1(2)) &
         + nbelow(d2,i2(1)) + nbelow(d2,i2(2))
      End Select
      if(mod(i,2).ne.0) E = -E

      End Subroutine Det_me


!======================================================================
      Subroutine Def_conf_dets(cf,JT,no,ipo1,iq,nc,is,Jsh,Vsh,Jin)
!======================================================================
!     determinants with MJ=J for the given configuration, and
!     the expansions of all states of this configuration
!----------------------------------------------------------------------
      Use DF_orbitals, only: jbs
      Type(conf_type), intent(inout) :: cf
      Integer, intent(in) :: JT,no,ipo1(no),iq(no),nc,is(nc), &
                             Jsh(no,nc),Vsh(no,nc),Jin(no,nc)
      Integer :: i,j,k,l,m,ic,nd,ipass,mdt,mq,isign,JW,JQ,jj,M1,M2
      Integer :: jo(no),md(no),mrest(no+1),id(no),MJi(0:no),it(no)
      Integer, allocatable :: MJs(:,:),idet(:),ids(:,:)
      Integer(ib), allocatable :: ds(:,:,:)
      Real(8), allocatable :: dc(:,:), cg(:,:,:)
      Real(8) :: x
      Integer, external :: Ndets_jq, Jterm
      Real(8), external :: DETC_jq, Clebsh2

      cf%nc = nc
      Allocate(cf%q(nopen)); cf%q=0
      Allocate(cf%is(nc)); cf%is = is

      if(no.eq.0) then                        ! only closed shells
       cf%nd = 1; Allocate(cf%det(nw,1),cf%C(nc,1)); cf%det=0; cf%C=1.d0
       Return
      end if

! ... phase from the order of shells in the c-file:

      isign = 1
      Do i = 1,no; Do j = i+1,no
       if(ipo1(i).gt.ipo1(j).and.mod(iq(i)*iq(j),2).ne.0) isign=-isign
      End do; End do

! ... determinants for each shell:

      mrest(no+1) = 0
      Do i = no,1,-1
       cf%q(ipo1(i)) = iq(i)
       jo(i) = jbs(iopen(ipo1(i)));  md(i) = Ndets_jq(jo(i),iq(i))
       mrest(i) = mrest(i+1) + iq(i)*(jo(i)+1-iq(i))
      End do
      mdt = maxval(md); mq = maxval(iq)
      Allocate(MJs(mdt,no),ds(nw,mdt,no),idet(mq))
      ds = 0
      Do i = 1,no; Do k = 1,md(i)
       Call DET_sh_jq(jo(i),iq(i),k,MJs(k,i),idet)
       Do j = 1,iq(i)
        l = ibase(ipo1(i)) + idet(j) - 1
        ds(l/64+1,k,i) = ibset(ds(l/64+1,k,i),mod(l,64))
       End do
      End do; End do

! ... all determinants with MJ=J (first pass - only their number):

      Do ipass = 1,2
       nd = 0; i = 1; id(1) = 0; MJi(0) = 0
       Do While(i.gt.0)
        id(i) = id(i) + 1
        if(id(i).gt.md(i)) then; i=i-1; Cycle; end if
        MJi(i) = MJi(i-1) + MJs(id(i),i)
        if(iabs(JT-MJi(i)).gt.mrest(i+1)) Cycle
        if(i.lt.no) then; i=i+1; id(i)=0; Cycle; end if
        nd = nd + 1
        if(ipass.eq.1) Cycle
        ids(:,nd) = id
        Do j = 1,no; cf%det(:,nd) = ior(cf%det(:,nd),ds(:,id(j),j)); End do
       End do
       if(ipass.eq.1) then
        Allocate(ids(no,nd),cf%det(nw,nd),cf%C(nc,nd)); cf%det = 0
       end if
      End do
      cf%nd = nd

! ... expansion coefficients:

      m = max(maxval(Jsh),maxval(Jin))
      Allocate(dc(mdt,no),cg(0:m,0:m,no))
      Do ic = 1,nc
       Do i = 1,no
        it(i) = Jterm(jo(i),iq(i),0,Jsh(i,ic),Vsh(i,ic),JW,JQ)
        Do k = 1,md(i); dc(k,i) = DETC_jq(jo(i),iq(i),it(i),k); End do
        if(i.eq.1) Cycle
        Do j = 0,Jin(i-1,ic); M1 = 2*j-Jin(i-1,ic)
        Do k = 0,Jsh(i,ic);   M2 = 2*k-Jsh(i,ic)
         cg(j,k,i) = 0.d0; if(iabs(M1+M2).gt.Jin(i,ic)) Cycle
         cg(j,k,i) = Clebsh2(Jin(i-1,ic),M1,Jsh(i,ic),M2,Jin(i,ic),M1+M2)
        End do; End do
       End do

       Do k = 1,nd
        x = isign*dc(ids(1,k),1);  M1 = MJs(ids(1,k),1)
        Do i = 2,no
         if(x.eq.0.d0) Exit
         M2 = MJs(ids(i,k),i);  jj = Jin(i-1,ic)
         if(iabs(M1).gt.jj.or.iabs(M2).gt.Jsh(i,ic)) then
          x = 0.d0; Exit
         end if
         x = x * dc(ids(i,k),i) * cg((M1+jj)/2,(M2+Jsh(i,ic))/2,i)
         M1 = M1 + M2
        End do
        cf%C(ic,k) = x
       End do
      End do

      End Subroutine Def_conf_dets


!======================================================================
      Subroutine State_matrix_block(nc,msh,JT,noc,ipc,iqc,Jshellc, &
                                    Vshellc,Jintrac,HC,HB)
!======================================================================
!     Coulomb (HC) and Breit (HB) matrices for nc states with the same
!     JT and parity;  HB is not used for mbreit=0
!----------------------------------------------------------------------
      Integer, intent(in) :: nc,msh,JT,noc(nc),ipc(msh,nc),iqc(msh,nc), &
                             Jshellc(msh,nc),Vshellc(msh,nc),Jintrac(msh,nc)
      Real(8), intent(out) :: HC(nc,nc),HB(nc,nc)
      Type(conf_type), allocatable :: cf(:)
      Integer, allocatable :: no(:),ip(:,:),iq(:,:),Js(:,:),Vs(:,:),Ji(:,:), &
                              igr(:),ifirst(:),is(:)
      Real(8), allocatable :: D(:,:,:),T(:,:),W(:,:)
      Integer :: i,j,k,m,ic,ig,jg,ng,ne,n2, d1,d2,kb,mk,l2(nso)
      Real(8) :: E(2)
      Logical :: any2

      HC = 0.d0; if(mb.eq.2) HB = 0.d0

! ... remove shells which are closed in all states:

      Allocate(no(nc),ip(msh,nc),iq(msh,nc),Js(msh,nc),Vs(msh,nc),Ji(msh,nc))
      Do ic = 1,nc; k = 0
       Do i = 1,noc(ic)
        if(iqc(i,ic).eq.0.or.ipo(ipc(i,ic)).eq.0) Cycle
        k=k+1; ip(k,ic)=ipo(ipc(i,ic)); iq(k,ic)=iqc(i,ic)
        Js(k,ic)=Jshellc(i,ic); Vs(k,ic)=Vshellc(i,ic); Ji(k,ic)=Jintrac(i,ic)
       End do
       no(ic) = k
      End do

! ... group states with the same configuration:

      Allocate(igr(nc),ifirst(nc)); ng = 0
      Do ic = 1,nc; igr(ic) = 0
       Do ig = ng,1,-1; j = ifirst(ig); k = no(ic)
        if(no(j).ne.k) Cycle
        if(any(ip(1:k,j).ne.ip(1:k,ic))) Cycle
        if(any(iq(1:k,j).ne.iq(1:k,ic))) Cycle
        igr(ic) = ig; Exit
       End do
       if(igr(ic).eq.0) then; ng=ng+1; ifirst(ng)=ic; igr(ic)=ng; end if
      End do

      Allocate(cf(ng))
      Do ig = 1,ng
       m = count(igr.eq.ig); Allocate(is(m)); is = pack((/(i,i=1,nc)/),igr.eq.ig)
       k = no(ifirst(ig)); j = ifirst(ig)
       Call Def_conf_dets(cf(ig),JT,k,ip(1:k,j),iq(1:k,j),m,is, &
                          Js(1:k,is),Vs(1:k,is),Ji(1:k,is))
       Deallocate(is)
      End do

      ne = sum(cf(1)%q);  mk = maxval(cf(:)%nd)
      Allocate(D(mk,mblock,mb))

! ... loop over pairs of configurations:

      Do jg = 1,ng
      Do ig = jg,ng
       if(sum(iabs(cf(ig)%q-cf(jg)%q)).gt.4) Cycle
       Allocate(T(cf(ig)%nc,mblock),W(cf(ig)%nc,cf(jg)%nc))

        Do kb = 1,cf(jg)%nd,mblock
         m = min(mblock,cf(jg)%nd-kb+1);  any2 = .false.
         D(1:cf(ig)%nd,1:m,:) = 0.d0
         Do d2 = 1,m
          Call Get_bits(cf(jg)%det(:,kb+d2-1),n2,l2)
          Do d1 = 1,cf(ig)%nd
           if(ndiff(cf(ig)%det(:,d1),cf(jg)%det(:,kb+d2-1)).gt.4) Cycle
           Call Det_me(cf(ig)%det(:,d1),cf(jg)%det(:,kb+d2-1),ne,l2,E)
           D(d1,d2,1:mb) = E(1:mb); any2 = .true.
          End do
         End do
         if(.not.any2) Cycle
         Do i = 1,mb
          Call DGEMM('N','N',cf(ig)%nc,m,cf(ig)%nd,1.d0,cf(ig)%C,cf(ig)%nc, &
                     D(1,1,i),mk,0.d0,T,cf(ig)%nc)
          Call DGEMM('N','T',cf(ig)%nc,cf(jg)%nc,m,1.d0,T,cf(ig)%nc, &
                     cf(jg)%C(1,kb),cf(jg)%nc,0.d0,W,cf(ig)%nc)
          if(i.eq.1) HC(cf(ig)%is,cf(jg)%is) = HC(cf(ig)%is,cf(jg)%is) + W
          if(i.eq.2) HB(cf(ig)%is,cf(jg)%is) = HB(cf(ig)%is,cf(jg)%is) + W
         End do
        End do

       if(ig.ne.jg) then
        HC(cf(jg)%is,cf(ig)%is) = transpose(HC(cf(ig)%is,cf(jg)%is))
        if(mb.eq.2) &
        HB(cf(jg)%is,cf(ig)%is) = transpose(HB(cf(ig)%is,cf(jg)%is))
       end if
       Deallocate(T,W)
      End do; End do

      End Subroutine State_matrix_block


!======================================================================
      Integer Function ndiff(d1,d2)
!======================================================================
!     number of different bits
!----------------------------------------------------------------------
      Integer(ib), intent(in) :: d1(nw),d2(nw)
      Integer :: i
      ndiff = 0
      Do i = 1,nw; ndiff = ndiff + popcnt(ieor(d1(i),d2(i))); End do
      End Function ndiff

      End Module state_matrix
