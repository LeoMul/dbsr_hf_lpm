!==================================================================
      Subroutine orthogonality(hfm,v)
!==================================================================
! ... Redefine the matrix to project out the vector v so that
! ... eigenvalues of  (H' - lamda S)x = 0 are orthogonal to v.
!              H' =>  (1 - Bvv^T ) H (1 - vv^TB)
!------------------------------------------------------------------
      Use DBS_grid,  only: ns,ms
      Use DBS_gauss, only: fppqq

      Implicit none
      Real(8), intent(inout) :: hfm(ms,ms)
      Real(8), intent(in) :: v(ms)
      Real(8) :: w(ms), x(ms), y(ms), s        ! LPM-SPEED: was w(ms), c(ms,ms)
      Integer :: i,j

      ! ..  w = B v
      w = MATMUL(fppqq,v)

! >>> LPM-SPEED (begin): (1-wv^T) H (1-vw^T) = H - w x^T - (y-sw) w^T,
!     x^T = v^T H,  y = H v,  s = v^T H v;  only matrix-vector products.
!     It replaces:
!     ! .. c = 1 - Bvv^T = 1 - wv^T
!     Do i=1,ms; Do j=1,ms
!       c(i,j)=-w(i)*v(j); if(i.eq.j) c(i,j)=c(i,j) + 1.d0
!     End do; End do
!     hfm = MATMUL(c,hfm)
!     c   = TRANSPOSE(c)
!     hfm = MATMUL(hfm,c)
      x = MATMUL(v,hfm)
      y = MATMUL(hfm,v)
      s = SUM(x*v)
      y = y - s*w
      Do j=1,ms; Do i=1,ms
        hfm(i,j) = hfm(i,j) - w(i)*x(j) - y(i)*w(j)
      End do; End do
! <<< LPM-SPEED (end)

      End Subroutine orthogonality
