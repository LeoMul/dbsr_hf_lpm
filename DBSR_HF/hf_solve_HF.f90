!=====================================================================
      Subroutine solve_HF
!=====================================================================
!     Solve the DF equations in turns
!---------------------------------------------------------------------
      Use DBS_grid
      Use dbsr_hf
      Use df_orbitals

      Implicit none
      Real(8) :: hfm(ms,ms), v(ms), et
      Real(8), external :: QUADR
      Integer :: ip, i,j, it
! >>> LPM-DAMP (begin)
      Integer :: ipos(1)
! <<< LPM-DAMP (end)
! >>> LPM-ADAPT (begin)
      Real(8), allocatable :: acc_i(:), dv(:), dv_old(:,:)
      Logical, allocatable :: have_dv(:)
      Real(8) :: aa, cosd
! <<< LPM-ADAPT (end)

      Real(8) :: t1,t2,t3,t4 , S1,S2
      Real(8), external :: RRTC

      t1 = RRTC()

      et = etotal
      dpm = 0.d0
! >>> LPM-ADAPT (begin): per-orbital damping starts at acc
      Allocate(acc_i(nbf), dv(ms), dv_old(ms,nbf), have_dv(nbf))
      acc_i = acc; dv_old = 0.d0; have_dv = .false.
! <<< LPM-ADAPT (end)
      Do it = 1,max_it
       write(log,'(//A,I6/A/)') 'Iteration ',it, &
                                '----------------'
       write(log,'(2x,a,9x,a,10x,a,9x,a/)')  'nl', 'e(nl)', 'dpm', 'ns'

! ... main iterations other orbitals:

       Do ip = 1,nwf; i=iord(ip); if(i.eq.0) Cycle

        Do j=i+1,nwf
         if(it.le.2) Cycle; if(rotate.eq.0) Cycle;  Call Rotate_ij(i,j)
        End do

        Call hf_matrix(i,hfm)

        ! .. diagonalize the hf matrix

        Call hf_eiv(i,hfm,v)


        dpm(i)=maxval(abs(p(1:ns,1,i)-v(1:ns)))/maxval(abs(p(:,1,i)))
        if(ip.eq.1) then
         if(dpm(i).lt.orb_tol) iord(i)=0
        else
         if(dpm(i).lt.orb_tol.and.iord(ip-1).eq.0) iord(i)=0
        end if

        write(log,'(A5,f16.8,1PD13.2,I8)')  ebs(i),e(i,i),dpm(i),mbs(i)

! >>> LPM-DAMP (begin): damped update  p_new = (1-acc)*v + acc*p_old
!     dpm(i) above is still from the undamped v, so convergence tests
!     keep their meaning; acc=0 (default) skips this block entirely.
       if(acc.gt.0.d0 .or. acc_adapt.gt.0) then      ! LPM-ADAPT: was (acc.gt.0.d0)
        ! .. align sign of v with old orbital (hf_eiv fixes sign by maxloc)
        S1 = QUADR(v,p(1,1,i),0)
        if(S1.lt.0.d0) v = -v
! >>> LPM-ADAPT (begin): choose damping aa for this orbital.
!     dv = undamped correction v-p_old, dv_old = the one from last iteration.
!     acc_adapt=1: compare directions of dv and dv_old:
!       reversed (cos<-0.2) -> oscillation -> move acc_i halfway to acc_max
!       same     (cos>+0.2) -> monotone    -> acc_i*0.8 (damping only slows)
        aa = acc
        if(acc_adapt.gt.0) then
         dv(1:ns)    = v(1:ns)    - p(1:ns,1,i)
         dv(ns+1:ms) = v(ns+1:ms) - p(1:ns,2,i)
         if(have_dv(i)) then
          cosd = dot_product(dv,dv_old(:,i)) / &
                 max(1.d-300, sqrt(dot_product(dv,dv)*dot_product(dv_old(:,i),dv_old(:,i))))
          if(cosd.lt.-0.2d0) then
           acc_i(i) = acc_i(i) + 0.5d0*(acc_max-acc_i(i))
          elseif(cosd.gt.0.2d0) then
           acc_i(i) = 0.8d0*acc_i(i); if(acc_i(i).lt.1.d-2) acc_i(i)=0.d0
          end if
          if(debug.gt.0) write(log,'(a5,a,f8.4,a,f6.3)') ebs(i),' cos(dv,dv_old) =',cosd,'  acc_i =',acc_i(i)
         end if
         dv_old(:,i) = dv; have_dv(i) = .true.
         aa = acc_i(i)
        end if
! <<< LPM-ADAPT (end)
        v(1:ns)    = (1.d0-aa)*v(1:ns)    + aa*p(1:ns,1,i)     ! LPM-ADAPT: acc -> aa
        v(ns+1:ms) = (1.d0-aa)*v(ns+1:ms) + aa*p(1:ns,2,i)     ! LPM-ADAPT: acc -> aa
        ! .. restore orthogonality (same constraints as in hf_eiv)
        Do j = 1,nwf
         if(j.eq.i) Cycle
         if(e(i,j) < 1.d-10) Cycle
         if(kbs(i).ne.kbs(j)) Cycle
         S2 = QUADR(v,p(1,1,j),0)
         v(1:ns)    = v(1:ns)    - S2*p(1:ns,1,j)
         v(ns+1:ms) = v(ns+1:ms) - S2*p(1:ns,2,j)
        End do
        ! .. renormalize
        S2 = QUADR(v,v,0)
        v = v/sqrt(S2)
        ! .. restore hf_eiv sign convention (largest coefficient > 0) so
        !    stored orbitals and dpm use the same phase as the original code
        ipos = maxloc(abs(v))
        if(v(ipos(1)).lt.0.d0) v = -v
       end if
! <<< LPM-DAMP (end)


        Call Put_pv(i,v)

        Call Check_tails(i)

        t3=RRTC()
        Call Update_int(i)
        t4=RRTC()
        time_update_int=time_update_int+t4-t3

        ! .. remove tail zero

        if(debug.gt.0) then
         Do j = 1,nwf
          if(i.eq.j) Cycle
          if(e(i,j) < 1.d-10) Cycle
          if(kbs(i).ne.kbs(j)) Cycle
          write(log,'(a,a,a,f16.8)') &
           'Orthogonality ',ebs(i),ebs(j),QUADR(p(1,1,i),p(1,1,j),0)
         End do
        end if

       End do ! over functions

       Call Energy
       write(log,'(/a,F16.8)') 'Etotal = ',etotal

       orb_diff =  maxval(abs(dpm(1:nwf)))
       scf_diff =  abs(et-etotal)/abs(etotal)
       et = etotal
       write(log,*)
       write(log,'(A,T25,1PD10.2)') 'Maximum orbital diff. ', orb_diff
       write(log,'(A,T25,1PD10.2)') 'Energy difference     ', scf_diff
       write(scr,'(a,F20.12,i5,1P2E10.2)') &
        'etotal,it,E_diff,orb_diff = ',etotal,it,scf_diff,orb_diff

       Call Boundary_conditions

       if ( orb_diff < orb_tol .and. scf_diff  < scf_tol ) Exit

      End do ! over iterations

! >>> LPM-WARN (begin): no convergence within max_it (loop ran out, it=max_it+1)
      if(it.gt.max_it) then
       write(scr,'(/a,i4,a)') 'WARNING: no convergence after max_it =',max_it,' iterations.'
       write(scr,'(a)') 'The SCF iterations may be stuck in an oscillation; try rerunning with'
       write(scr,'(a/)') 'damping, e.g. acc_adapt=1 (adaptive) or acc=0.4 (fixed).'
       write(log,'(/a,i4,a)') 'WARNING: no convergence after max_it =',max_it,' iterations.'
       write(log,'(a)') 'The SCF iterations may be stuck in an oscillation; try rerunning with'
       write(log,'(a/)') 'damping, e.g. acc_adapt=1 (adaptive) or acc=0.4 (fixed).'
      end if
! <<< LPM-WARN (end)

      if(debug.gt.0) &
      write(scr,'(a,T30,f10.2,a)') 'time_eiv:',time_hf_eiv,'  sec'
      if(debug.gt.0) &
      write(scr,'(a,T30,f10.2,a)') 'time_mat:',time_hf_matrix,'  sec'
      if(debug.gt.0) &
      write(scr,'(a,T30,f10.2,a)') 'time_int:',time_update_int,'  sec'

      End Subroutine solve_HF


!==================================================================
      Subroutine hf_eiv(i,hfm,v)
!==================================================================
!     Find the eigenvector v of hfm for the "positive-eneregy"
!     eigenvalue m=n-l. Each orthogonality condition to the lower
!     state reduces m - m - 1.  We supposed that nl orbitals are
!     ordered to their n-values.
!------------------------------------------------------------------
      Use DBS_grid
      Use DBS_gauss
      Use df_orbitals
      Use dbsr_hf
      Use zconst,  only: c_au

      Implicit none
      Integer, intent(in)    :: i
      Real(8), intent(inout) :: hfm(ms,ms)
      Real(8), intent(out)   :: v(ms)
      Real(8) :: aa(ms,ms),ss(ms,ms),w(3*ms),eval(ms),a(ms),s(ms),zz
      real(8) :: lpmt1, lpmt2
! >>> LPM-SPEED (begin)
      Real(8) :: gap
      Logical :: near
      Logical, allocatable, save :: warned(:)
! <<< LPM-SPEED (end)
      Integer :: j, jp, info, k,kk,m,mm, ipos(1)

      Real(8) :: t1,t2
      Real(8), external :: RRTC

      t1 = RRTC()

! ... apply orthogonality conditions for orbitals

      m = nbs(i)-lbs(i)
      Do j = 1,nwf
       if(i.eq.j) Cycle
       if(e(i,j) < 1.d-10) Cycle
       if(kbs(i).ne.kbs(j)) Cycle
       Call orthogonality(hfm,p(1,1,j))
       if(j.lt.i) m = m - 1
       if(debug.gt.0) write(log,'(a,a,a,a,i3)') &
        'Orthogonality ',ebs(i),ebs(j),' is applied, m =',m
      End do

! ... apply boundary conditions (delete extra B-splines)

      kk=0
      Do j=1,ms
       if(iprm(j,i).eq.0) Cycle; kk=kk+1
       k=0
       Do jp=1,ms
        if(iprm(jp,i).eq.0) Cycle
        k=k+1; a(k)=hfm(jp,j); s(k)=fppqq(jp,j)
       End do
       aa(1:k,kk)=a(1:k); ss(1:k,kk)=s(1:k)
      End do

! ... evaluates the eigenvalues and eigenvectors (LAPACK routine):
!      write(0,*) 'Entering dsygv'
      call cpu_time(lpmt1)
! >>> LPM-SPEED (begin): dsygv finds all eigenvectors, but we need only one
!     (except for out_nl). hf_eiv_one gives all eigenvalues and the vector
!     with index mm (selected as below), placed in the same column aa(:,mm)
      if(out_nl.gt.0.and.i.eq.nwf) then
       Call dsygv(1,'V','L',kk,aa,ms,ss,ms,eval,w,3*ms,INFO)
      else
       Call hf_eiv_one(kk,ms,aa,ss,eval,m,-1.999*c_au**2,gap,near,INFO)
       if(near) then
        write(log,'(a,a,a,1PE10.2,a)') 'WARNING: ',ebs(i), &
         ' eigenvalue is nearly degenerate, gap =',gap,' au; full dsygv is used'
        if(.not.allocated(warned)) then
         Allocate(warned(nbf)); warned = .false.
        end if
        if(.not.warned(i)) then      ! on screen only once for each orbital
         write(scr,'(/a,a,a,1PE10.2,a)') 'WARNING: ',ebs(i), &
          ' eigenvalue is nearly degenerate with a neighbour, gap =',gap,' au.'
         write(scr,'(a)') 'The full eigensolver (dsygv) is used instead of the one-vector solver.'
         write(scr,'(a/)') 'Check this orbital: the wanted state may be ambiguous (see log for all cases).'
         warned(i) = .true.
        end if
       end if
      end if
! <<< LPM-SPEED (end)
      call cpu_time(lpmt2)
!      write(0,*) 'Exiting dsygv',lpmt2-lpmt1
      if (info /= 0) then
       write(scr,'(a,i6)') 'Error in Eigenvalue routine, dsygv', info
       Stop ' '
      end if

      mm=0; zz = -1.999*c_au**2
      Do j=1,kk; mm = j; if(eval(j).gt.zz) Exit; End do
      mm = m + mm - 1

! ... save all solutions if nl > 0:

      if(out_nl.gt.0.and.i.eq.nwf) then
       nsol_nl = kk - mm + 1
       if(.not.allocated(p_nl)) Allocate(p_nl(ms,nsol_nl),e_nl(nsol_nl))
       p_nl = 0.d0; e_nl=0.d0
       Do m=mm,kk
        a(1:ms) = aa(1:ms,m);  v=0.d0; k=0
        Do j=1,ms
         if(iprm(j,i).eq.0) Cycle; k=k+1; v(j)=a(k)
        End do

        if (v(ks) < 0.d0) v = -v

        p_nl(:,m-mm+1)=v(:)
        e_nl(m-mm+1) = eval(m)
       End do
      end if

! ... restore the solutions in original B-spline net:

      a(1:ms) = aa(1:ms,mm);  v=0.d0; k=0
      Do j=1,ms
       if(iprm(j,i).eq.0) Cycle; k=k+1; v(j)=a(k)
      End do

      ipos=maxloc(abs(v))
      if(v(ipos(1)).lt.0.d0) v=-v

!      if (v(ks) < 0.d0) v = -v


      e(i,i) = eval(mm)

      if(debug.gt.0) then
       write(log,'(a,5E15.5)') 'eval =',eval(mm-2:mm+2)
       write(log,'(a,2i5,E15.5)') 'we choose m,mm,e =',m,mm,eval(mm)
      end if

      t2 = RRTC()
      time_hf_eiv = time_hf_eiv + t2-t1

      End Subroutine hf_eiv


! >>> LPM-SPEED (begin)
!======================================================================
      Subroutine hf_eiv_one(n,ms,aa,ss,eval,m,zz,gap,near,info)
!======================================================================
!     Generalized problem  aa*x = eval*ss*x  (lower triangles are used):
!     same steps as in LAPACK dsygv, but only one eigenvector is found,
!     namely the m-th one above the energy zz.
!     On exit: eval - all eigenvalues, aa(:,mm) - the chosen vector, x^T*ss*x=1
!
!     One vector is well defined only if its eigenvalue is separated from the
!     neighbours: gap - distance to the nearest one. If gap is comparable with
!     the rounding errors of eigenvalues (~ epsilon*max|eval|, usually 3e-8 au;
!     we require 1e4 times more), near=.true. and all vectors are found by dsygv
!----------------------------------------------------------------------
      Implicit none
      Integer, intent(in) :: n,ms,m
      Integer, intent(out) :: info
      Real(8), intent(in) :: zz
      Real(8), intent(inout) :: aa(ms,ms),ss(ms,ms)
      Real(8), intent(out) :: eval(ms), gap
      Logical, intent(out) :: near
      Integer, parameter :: nb = 32
      Real(8) :: d(n),e(n),ee(n),tau(n),x(n),w(1),work((nb+5)*n)
      Real(8) :: a0(n,n),s0(n,n),y(n)
      Integer :: j,mm, iblock(n),isplit(n),iwork(n),ifail(1)

      near = .false.; gap = 0.d0
      a0 = aa(1:n,1:n); s0 = ss(1:n,1:n)

! ... reduction to the standard problem and then to tridiagonal form (d,e)

      Call dpotrf('L',n,ss,ms,info);                              if(info.ne.0) Return
      Call dsygst(1,'L',n,aa,ms,ss,ms,info);                      if(info.ne.0) Return
      Call dsytrd('L',n,aa,ms,d,e,tau,work,size(work),info);      if(info.ne.0) Return

! ... all eigenvalues:

      eval(1:n) = d; ee = e
      Call dsterf(n,eval,ee,info);                                if(info.ne.0) Return

      mm=0
      Do j=1,n; mm = j; if(eval(j).gt.zz) Exit; End do
      mm = m + mm - 1

! ... check the separation from the neighbours:

      gap = huge(gap)
      if(mm.gt.1) gap = min(gap, eval(mm)-eval(mm-1))
      if(mm.lt.n) gap = min(gap, eval(mm+1)-eval(mm))
      if(gap.lt.1.d4*epsilon(gap)*maxval(abs(eval(1:n)))) then
       near = .true.
       aa(1:n,1:n) = a0; ss(1:n,1:n) = s0
       Call dsygv(1,'V','L',n,aa,ms,ss,ms,eval,work,size(work),info)
       Return
      end if

! ... eigenvector mm by inverse iterations, and back transformation:

      w(1) = eval(mm); iblock = 1; isplit = n
      Call dstein(n,d,e,1,w,iblock,isplit,x,n,work,iwork,ifail,info);  if(info.ne.0) Return
      Call dormtr('L','L','N',n,1,aa,ms,tau,x,n,work,size(work),info); if(info.ne.0) Return
      Call dtrsv('L','T','N',n,ss,ms,x,1)

! ... one inverse iteration with the original matrices, to remove the
!     rounding errors of the reduction:

      Call dsymv('L',n,1.d0,s0,n,x,1,0.d0,y,1)
      a0 = a0 - eval(mm)*s0
      Call dsysv('L',n,1,a0,n,iwork,y,n,work,size(work),info)
      if(info.lt.0) Return
      if(info.eq.0) then
       Call dsymv('L',n,1.d0,s0,n,y,1,0.d0,x,1)
       x = y/sqrt(dot_product(x,y))
      end if
      info = 0

      aa(1:n,mm) = x

      End Subroutine hf_eiv_one
! <<< LPM-SPEED (end)
