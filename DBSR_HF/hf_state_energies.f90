!======================================================================
      Subroutine State_energies
!======================================================================
! ... calculation and output of the state energies obtained in CI procedure
!----------------------------------------------------------------------
      Use DBSR_hf
      Use DF_orbitals
      Use hf_energy
      Use state_matrix                          ! LPM-STATES

      Implicit none

      Integer, allocatable :: noc(:)
      Integer, allocatable :: nnc(:,:), knc(:,:),lnc(:,:),jnc(:,:),iqc(:,:),inc(:,:),ipc(:,:)
      Integer, allocatable :: Jshellc(:,:),Vshellc(:,:),Jintrac(:,:)
      Integer :: njbl
      Integer, allocatable :: JT(:), JP(:), JTc(:), ipe(:), index(:)
      Integer, parameter :: mlab = 200
      Character(mlab), allocatable :: Labels(:)
      Integer :: ilabel=0

      Integer :: i, ic,jc, ii, ip, i1,i2, k, iset, info, nsol, ib, nc
      Integer, external :: Ifind_orb, Jdef_ncfg

      Real(8) :: C, E1, SE, VP
      Real(8), allocatable :: HC(:,:), HB(:,:), H(:,:), HX(:,:)
      Real(8), allocatable :: eval(:), EE_coul(:),EE_breit(:),EE_self(:),EE_vacpol(:), &
                              EE_tot(:)

      AF_cfg = trim(name)//BF_cfg
      Call Read_aarg('c',AF_cfg)
      inquire(file=AF_cfg,number=i)
      if(i.gt.0) Close(i)
      open(nuc,file=AF_cfg)
      rewind(nuc)

      nconf = Jdef_ncfg(nuc)

      if(nconf.le.0) Return

! ... define all states from c-file:

      Allocate(noc(nconf), nnc(msh,nconf), knc(msh,nconf),lnc(msh,nconf), &
               jnc(msh,nconf), iqc(msh,nconf),inc(msh,nconf),ipc(msh,nconf), &
               Jshellc(msh,nconf),Vshellc(msh,nconf),Jintrac(msh,nconf), &
               JT(nconf), JP(nconf), JTc(0:nconf), Labels(nconf) )

      AF_cfg = trim(name)//BF_cfg
      Call Read_aarg('c',AF_cfg)
      inquire(file=AF_cfg,number=i)
      if(i.gt.0) Close(i)
      open(nuc,file=AF_cfg)
      rewind(nuc)

      ic = 0;  njbl = 0; JTc = 0
      Do
       read(nuc,'(a)') CONFIG
       if(CONFIG(6:6).ne.'(') Cycle
       read(nuc,'(a)') SHELLJ
       read(nuc,'(5x,a)') INTRAJ
       ic = ic + 1
       Call Decode_cjj(CONFIG,SHELLJ,INTRAJ, &
         noc(ic),nnc(1,ic),knc(1,ic),lnc(1,ic),jnc(1,ic),iqc(1,ic),inc(1,ic), &
         Jshellc(1,ic),Vshellc(1,ic),Jintrac(1,ic) )
       no = noc(ic); ip=0

       Do i=1,no
        ip = ip + lnc(i,ic)*iqc(i,ic)
       End do
       JT(ic) = Jintrac(noc(ic),ic)
       JP(ic) = (-1) ** ip

       if(ic.eq.1) then
        njbl = njbl + 1; JTc(njbl)=ic
       else
        if(JT(ic).eq.JT(ic-1).and.JP(ic).eq.JP(ic-1)) then
         JTc(njbl) = ic
        else
         njbl = njbl + 1; JTc(njbl)=ic
        end if
       end if
       iset = 0
       Call labelc_jj (mlab,Labels(ic),iset, &
            no,nnc(1,ic),lnc(1,ic),knc(1,ic),jnc(1,ic),inc(1,ic),iqc(1,ic), &
            Jshellc(1,ic),Vshellc(1,ic),Jintrac(1,ic) )
       ii=LEN_TRIM(Labels(ic)); if(ii.gt.ilabel) ilabel=ii

       ! ... add core:
       if(ncore.gt.0) then
        noc(ic) = no + ncore
        nnc(ncore+1:ncore+no,ic) =  nnc(1:no,ic)
        lnc(ncore+1:ncore+no,ic) =  lnc(1:no,ic)
        knc(ncore+1:ncore+no,ic) =  knc(1:no,ic)
        jnc(ncore+1:ncore+no,ic) =  jnc(1:no,ic)
        inc(ncore+1:ncore+no,ic) =  inc(1:no,ic)
        iqc(ncore+1:ncore+no,ic) =  iqc(1:no,ic)
        nnc(1:ncore,ic) = n_core(1:ncore)
        lnc(1:ncore,ic) = l_core(1:ncore)
        knc(1:ncore,ic) = k_core(1:ncore)
        jnc(1:ncore,ic) = j_core(1:ncore)
        inc(1:ncore,ic) = 0
        iqc(1:ncore,ic) = j_core(1:ncore)+1
        Jshellc(ncore+1:ncore+no,ic) =  Jshellc(1:no,ic)
        Vshellc(ncore+1:ncore+no,ic) =  Vshellc(1:no,ic)
        Jintrac(ncore+1:ncore+no,ic) =  Jintrac(1:no,ic)
        Jshellc(1:ncore,ic)=0
        Vshellc(1:ncore,ic)=0
        Jintrac(1:ncore,ic)=0
       end if

       Do i=1,noc(ic)
        ipc(i,ic) = Ifind_orb(nnc(i,ic),knc(i,ic),inc(i,ic))
       End do


       if(ic.eq.nconf) Exit
      End do
      close(nuc)

! >>> LPM-STATES (begin): the matrix is calculated for each J-block in module
!     state_matrix, instead of storing all angular coefficients in rk4_data

      if(mbreit.eq.0) Call State_matrix_init(nbf,0,nconf,msh,noc,ipc,iqc)
      if(mbreit.gt.0) Call State_matrix_init(nbf,1,nconf,msh,noc,ipc,iqc)

! ... QED corrections (the same for all states, they depend on qsum):

      SE = 0.d0; VP = 0.d0
      if(mbreit.gt.0) then
       Call Self_energy(SE);  Call VP_energy(VP)
      end if

      Allocate(EE_coul(nconf),EE_breit(nconf),EE_self(nconf), &
               EE_vacpol(nconf), EE_tot(nconf) )
      EE_coul=0.d0; EE_breit=0.d0; EE_self=0.d0; EE_vacpol=0.d0

      Allocate(ipe(nconf),index(nconf))

      AF = trim(name)//'.j'
      open(nuc,file=AF)
      write(nuc,'(a,i4)') 'ncfg = ',nconf
      write(nuc,'(a,i4)') 'nsol = ',nconf
      write(nuc,'(/a)') 'Solutions:'

      nsol = 0
      Do ib = 1,njbl
       i1 = JTc(ib-1)+1; i2=JTc(ib); nc = i2-i1+1

       Allocate(HC(nc,nc),H(nc,nc),eval(nc))
       if(mbreit.eq.0) Allocate(HB(1,1))
       if(mbreit.gt.0) Allocate(HB(nc,nc))

       Call State_matrix_block(nc,msh,JT(i1),noc(i1),ipc(1,i1),iqc(1,i1), &
                   Jshellc(1,i1),Vshellc(1,i1),Jintrac(1,i1),HC,HB)

       H = HC;  if(mbreit.gt.0) H = H + HB
       Do i = 1,nc;  H(i,i) = H(i,i) + SE + VP; End do

       Call LAP_DSYEVD(nc,H,eval,info)

       if(mbreit.gt.0) then
        Allocate(HX(nc,nc))
        Call DSYMM('L','L',nc,nc,1.d0,HC,nc,H,nc,0.d0,HX,nc)
        Do k=1,nc; EE_coul (nsol+k) = SUM(H(:,k)*HX(:,k)); End do
        Call DSYMM('L','L',nc,nc,1.d0,HB,nc,H,nc,0.d0,HX,nc)
        Do k=1,nc; EE_breit(nsol+k) = SUM(H(:,k)*HX(:,k)); End do
        EE_self(nsol+1:nsol+nc) = SE;  EE_vacpol(nsol+1:nsol+nc) = VP
        Deallocate(HX)
       end if

       ipe = 0
       Do k = 1,nc
        C=0.d0; ii=0                 ! find the leading component
        Do i=1,nc
         if(ipe(i).ne.0) Cycle
         if(abs(H(i,k)).le.C) Cycle
         C=abs(H(i,k)); ii=i
        End do
        ipe(ii)=k
        nsol = nsol + 1
        write(nuc,'(i8,2x,a)')  nsol, TRIM(Labels(ii+i1-1))
        write(nuc,'(f16.8,3i8,f16.4)')  eval(k), JT(i1), i1,i2, EVAL(k)*au_eV
        write(nuc,'(6f20.15)') H(1:nc,k)

        EE_tot(nsol) =  eval(k);  index(nsol)=ii+i1-1
       End do

       Deallocate(HC,HB,H,eval)
      End do  ! over J-blocks, ib

      Call State_matrix_free
! <<< LPM-STATES (end)

! ... output of state energies:


      Call SORTR(nconf,EE_tot,ipe)

      write(log,'(/a/)') 'Atomic state energies:'

      E1 = EE_tot(ipe(1))

      Do jc=1,nconf;  ic = ipe(jc); etotal = EE_tot(ic)
                      configuration = labels(index(ic)); ii = ilabel

       if(mbreit.eq.0) then

        write(log,'(a,F25.15,a,3x,F14.5,a)') configuration(1:ii),etotal,' au', &
            (etotal-E1)*au_eV,' eV'

       else
        SHELLJ = ' '
        if(jc.eq.1)  write(log,'(a,a16,3a13,a16)') &
                     SHELLJ(1:ii),'Coulomb','Breit','Self','Vacpol','Total'

        write(log,'(a,f16.4,3F13.4,f16.5)') configuration(1:ii),EE_coul(ic)*au_eV, &
         EE_breit(ic)*au_eV,EE_self(ic)*au_eV,EE_vacpol(ic)*au_eV,(etotal-E1)*au_eV
       end if

      End do ! over configurations, jc

      End Subroutine State_energies



!======================================================================
      Subroutine labelc_jj (mlab,Lab,iset,no,nn,ln,kn,jn,in,iq, &
                                          Jshell,Vshell,Jintra)
!======================================================================
!     Lab  ->   packed configuration notation
!     iset = 0 -> all set numbers forced to 0
!----------------------------------------------------------------------
      Implicit none
      Integer, intent(in) :: mlab,iset
      Integer, intent(in) :: no,nn(no),ln(no),kn(no),jn(no),in(no),iq(no), &
                             Jshell(no),Vshell(no),Jintra(no)
      Character(mlab), intent(out) ::  Lab
      Character(5) :: EL
      Character(5), external :: ELi
      Integer :: i,ii,j,jj,k,kk, JT,JV,JW,JQ
      Integer, external :: Jterm, Jparity
      Lab = ' '

      k=1
      Do i=1,no; if(iq(i).lt.1) Cycle

       kk = jn(i)+1
       if(k.eq.1.and.no-i.ge.2.and.iq(i).eq.kk) Cycle

       ! ... orbital

       ii=in(i); if(iset.eq.0) ii=0
       EL=ELi(nn(i),kn(i),ii)
       Do j = 1,5
        if(EL(j:j).eq.' ') Cycle
        Lab(k:k)=EL(j:j); k=k+1
       End do

       ! ... number of electrons

       if(iq(i).gt.0.and.iq(i).le.9) then
        write(Lab(k:k),'(a)') '('; k=k+1
        write(Lab(k:k),'(i1)') iq(i); k=k+1
        write(Lab(k:k),'(a)') ')'; k=k+1
       elseif(iq(i).gt.9) then
        write(Lab(k:k),'(a)') '('; k=k+1
        write(Lab(k:k+1),'(i2)') iq(i); k=k+2
        write(Lab(k:k),'(a)') ')'; k=k+1
       end if
       Lab(k:k)='.'; k=k+1

       ! ... shell term

       if(Jterm (jn(i),iq(i),-1,JT,JV,JW,JQ).gt.1) then
        k=k-1;  Lab(k:k)='_'; k=k+1

        kk = mod(Jshell(i),2)
        if(kk.eq.0) then
         jj = Jshell(i)/2
         if(jj.le.9) then
          write(Lab(k:k),'(i1)') jj; k=k+1
         else
          write(Lab(k:k+1),'(i2)') jj; k=k+2
         end if
        else
         jj = Jshell(i)
         if(jj.le.9) then
          write(Lab(k:k),'(i1)') jj; k=k+1
         else
          write(Lab(k:k+1),'(i2)') jj; k=k+2
         end if
          write(Lab(k:k+1),'(a2)') '/2'; k=k+2
        end if

        Lab(k:k)='.'; k=k+1

       end if

       ! ... intermediate term

       if(no.gt.1.and.i.eq.1) Cycle
       kk = 0
       if(i.gt.1) then
        if(iabs(Jshell(i)-Jintra(i-1)).lt.Jshell(i)+Jintra(i-1)) kk=1
       end if

       if(kk.eq.1.or.i.eq.no) then
        kk = mod(Jintra(i),2)
        if(kk.eq.0) then
         jj = Jintra(i)/2
         if(jj.le.9) then
          write(Lab(k:k),'(i1)') jj; k=k+1
         else
          write(Lab(k:k+1),'(i2)') jj; k=k+2
         end if
        else
         jj = Jintra(i)
         if(jj.le.9) then
          write(Lab(k:k),'(i1)') jj; k=k+1
         else
          write(Lab(k:k+1),'(i2)') jj; k=k+2
         end if
          write(Lab(k:k+1),'(a2)') '/2'; k=k+2
        end if
        if(i.ne.no) then; Lab(k:k)='_'; k=k+1; end if
       end if

      if(k-1.gt.mlab) write(*,*) 'Label_jj too long'

      End do

      i = Jparity(no,ln,iq); if(i.eq.-1) LAB(k:k)='*'

      End Subroutine labelc_jj

! >>> LPM-STATES (begin)
!======================================================================
      Subroutine LAP_DSYEVD(n,A,eval,info)
!======================================================================
!     Call LAPACK procedure DSYEVD (divide and conquer, much faster than
!     DSYEV for big matrices) to obtain the eigenvalues (eval) and
!     eigenvectors (A) for Real symmetric matrix A(n,n)
!---------------------------------------------------------------------
      Implicit none
      Integer, intent(in) :: n
      Integer, intent(out) :: info
      Real(8) :: A(n,n), eval(n), x(1)
      Real(8), allocatable :: work(:)
      Integer, allocatable :: iwork(:)
      Integer :: lwork,liwork,ix(1)

      Call DSYEVD('V','L',n,A,n,eval,x,-1,ix,-1,INFO)
      lwork = x(1); liwork = ix(1)
      Allocate(work(lwork),iwork(liwork))
      Call DSYEVD('V','L',n,A,n,eval,work,lwork,iwork,liwork,INFO)
      if(INFO.ne.0) write(*,*) 'LAP_DSYEVD: DSYEVD(lapack) gives INFO = ',INFO

      End Subroutine LAP_DSYEVD
! <<< LPM-STATES (end)
