!======================================================================
      Subroutine get_estimates
!======================================================================
!     Get initial estimates:
!     (1) read from bsw.inp
!     (2) screened hydrogenic
!----------------------------------------------------------------------
      Use DBS_grid
      Use DBSR_HF
      Use df_orbitals
! >>> LPM-EGUESS (begin)
      Use DBS_gauss, only: fppqq
      Use zconst,    only: c_au
! <<< LPM-EGUESS (end)

      Implicit none
      Real(8) :: zz,ss,s
      Real(8), external :: QUADR
      Integer :: i, j,k, nnl
      Integer, allocatable :: nl(:)
      Real(8), allocatable :: qnl(:), snl(:)
      Integer, external :: ipointer
! >>> LPM-EGUESS (begin)
      Real(8), allocatable :: e_src(:), hfm(:,:), v(:)
      Character(10), allocatable :: src(:)
      Real(8) :: za, gam, efock
! <<< LPM-EGUESS (end)

      write(log,'(//a/)') 'Initial estimations for orbitals:'

! ... Read AF_inp for the fixed orbitals or initial estimates

      AF_inp=trim(name)//BF_inp
      Call Read_apar(inp,'inp',AF_inp)
      Call Read_aarg('inp',AF_inp)

      if(Icheck_file(AF_inp).ne.0) then
       open(nuw,file=AF_inp,form='UNFORMATTED')
       i = INDEX(AF_inp,'.',BACK=.TRUE.)
       if(AF_inp(i:).eq.'.w')  Call Read_GRASP(nuw)
       if(AF_inp(i:).eq.'.bsw')  Call Read_pqbs(nuw)
      end if

! >>> LPM-EGUESS (begin): remember where each initial orbital came from
      Allocate(e_src(nbf), src(nbf)); e_src = 0.d0; src = ' '
      Do i = 1,nbf
       if(mbs(i).eq.0) Cycle
       e_src(i) = e(i,i)
       src(i) = 'file'
       j = INDEX(AF_inp,'.',BACK=.TRUE.)
       if(j.gt.0) src(i) = AF_inp(j+1:)
      End do
! <<< LPM-EGUESS (end)

      Allocate(nl(nwf),qnl(nwf),snl(nwf))

      nl=0; nnl = 0
      Do i = 1, nbf
       j = ipointer(nwf,nl,nbs(i)*1000+lbs(i))
       if(j.gt.0) then
        qnl(j) = qnl(j) + qsum(i)
       else
        nnl=nnl+1; nl(nnl) =  nbs(i)*1000+lbs(i)
                   qnl(nnl) = qsum(i)
       end if
      End do

      ss = 0.d0
      Do i = 1,nnl
       s =  max(0.d0,qnl(i)-1.d0)
       snl(i) = ss + s
       ss = ss + qnl(i)
      End do


      Do i = 1, nbf
       j = ipointer(nnl,nl,nbs(i)*1000+lbs(i))

       ss = snl(j); zz = z-ss

       if(mbs(i) /= 0) Cycle     ! We have an initial estimate

       Call bdcwf_pq(nbs(i),kbs(i),zz,p(1,1,i),p(1,2,i))
       mbs(i) = ns - 1
       Do j=nsp-1,nsp/3,-1
        if(abs(p(j,1,i)).gt.end_tol/1000) Exit   ! ???
        mbs(i) = j - 1
       End do

! ... set orthogonality constraints:

       Do j = 1,i-1
        if (kbs(i) /= kbs(j)) Cycle
        S=QUADR(p(1,1,i),p(1,1,j),0)
        if(abs(S).lt.Eps_ovl) Cycle
        p(:,:,i) = p(:,:,i) - s * p(:,:,j)
       End do
       S=QUADR(p(1,1,i),p(1,1,i),0)

       p(:,:,i) = p(:,:,i)/ sqrt(S)

       write(log,'(a,a,f5.2)') ebs(i),&
       ' - hydrogenic orbital with screening ',ss

! >>> LPM-EGUESS (begin): Dirac point-nucleus energy for charge zz
       src(i) = 'hydrogenic'
       za = max(zz,0.d0)/c_au
       if(za.lt.abs(kbs(i))) then
        gam = sqrt(dble(kbs(i))**2 - za**2)
        e_src(i) = c_au**2 * (1.d0/sqrt(1.d0 + (za/(nbs(i)-abs(kbs(i))+gam))**2) - 1.d0)
       end if
! <<< LPM-EGUESS (end)

      End do  ! over orbitals

      Call Check_tails(0)

      Call update_int(0)
      Call Energy

! >>> LPM-EGUESS (begin): orbital energies of the initial estimates.
!     e(source): energy stored in the bsw/w file, or the hydrogenic
!                Dirac energy for the screened charge;
!     <F>      : expectation value of the DF operator built from the
!                initial orbitals, i.e. directly comparable to e(nl)
!                printed in the iterations.
      write(log,'(//a/)') 'Initial-estimate orbital energies:'
      write(log,'(2x,a,6x,a,9x,a,12x,a/)') 'nl','source','e(source)','<F>'
      Allocate(hfm(ms,ms), v(ms))
      Do i = 1,nbf
       efock = 0.d0
       if(qsum(i).gt.0.d0) then
        Call hf_matrix(i,hfm)
        v(1:ns) = p(1:ns,1,i); v(ns+1:ms) = p(1:ns,2,i)
        efock = dot_product(v,matmul(hfm,v)) / dot_product(v,matmul(fppqq,v))
        write(log,'(a5,2x,a10,2f16.8)') ebs(i),src(i),e_src(i),efock
       else
        write(log,'(a5,2x,a10,f16.8,a)') ebs(i),src(i),e_src(i),'      (qsum=0)'
       end if
      End do
      Deallocate(hfm, v, e_src, src)
      time_hf_matrix = 0.d0       ! do not count these calls in the SCF timing
! <<< LPM-EGUESS (end)

      End Subroutine get_estimates


