! Relative accuracy of the singular values computed by DBDSDC with
! COMPQ = 'I' (issue #316).  Divide and conquer alone resolves singular
! values only to O(EPS*norm(B)); with COMPQ = 'N' the values come from
! dqds and have high relative accuracy.  The two must agree, and both
! must match exact singular values to high relative accuracy.
!
! Matrix 1 is the bidiagonal produced by DGEBRD from the EigTool
! companion matrix of issue #316 (N = 26).  Matrix 2 is a graded
! bidiagonal with exact zeros on the diagonal and the off-diagonal.
! Reference values were computed in 450-digit arithmetic.  Each matrix
! is tested as upper and as lower bidiagonal.
program test_dbdsdc_relative_accuracy
  use, intrinsic :: iso_fortran_env, only: wp => real64
  implicit none
  integer, parameter :: n1 = 26, n2 = 40
  real(wp), parameter :: d1(26) = [ &
    -1.00000000000000000e+00_wp, &
    4.56198285028156834e+26_wp, &
    -9.88371889395250447e-01_wp, &
    -1.00000000000000000e+00_wp, &
    -9.99999999999999667e-01_wp, &
    -1.00000000000000022e+00_wp, &
    9.99999999999999778e-01_wp, &
    9.99999999999999889e-01_wp, &
    9.99999999999999889e-01_wp, &
    -9.99999999999999889e-01_wp, &
    9.99999999999999889e-01_wp, &
    9.99999999999999667e-01_wp, &
    1.00000000000000000e+00_wp, &
    1.00000000000000000e+00_wp, &
    1.00000000000000022e+00_wp, &
    -9.99999999999999778e-01_wp, &
    -9.99999999999999778e-01_wp, &
    1.00000000000000000e+00_wp, &
    1.00000000000000000e+00_wp, &
    1.00000000000000000e+00_wp, &
    1.00000000000000000e+00_wp, &
    -9.99999999999999778e-01_wp, &
    1.00000000000000000e+00_wp, &
    -9.99999999999999889e-01_wp, &
    -1.00000000000000000e+00_wp, &
    0.00000000000000000e+00_wp ]
  real(wp), parameter :: e1(25) = [ &
    -4.03291461126605719e+26_wp, &
    -1.52055937908599254e-01_wp, &
    9.72684580033990832e-17_wp, &
    9.03559654887411057e-17_wp, &
    2.77556947584858384e-17_wp, &
    -1.43656819458868248e-18_wp, &
    -8.58689702652658721e-17_wp, &
    -1.56580326015149391e-16_wp, &
    -7.81829305680782223e-19_wp, &
    -3.67680837941802820e-17_wp, &
    -2.22044612498905271e-16_wp, &
    -7.66658453832988622e-20_wp, &
    -5.59459584466155342e-16_wp, &
    -2.77556519371975905e-16_wp, &
    1.73505431667341217e-18_wp, &
    -1.26631469807640477e-17_wp, &
    1.16226472890447382e-16_wp, &
    -2.12172599088810181e-22_wp, &
    1.05407705886805446e-16_wp, &
    8.58248577686536764e-17_wp, &
    2.77598104572970990e-17_wp, &
    7.73748830624827142e-18_wp, &
    -2.38524478007037455e-17_wp, &
    2.06789541544981359e-16_wp, &
    0.00000000000000000e+00_wp ]
  real(wp), parameter :: s1(26) = [ &
    6.0890136958317309697e+26_wp, &
    1.0000000000000004781_wp, &
    1.0000000000000003581_wp, &
    1.0000000000000002204_wp, &
    1.0000000000000001609_wp, &
    1.0000000000000000681_wp, &
    1.0000000000000000625_wp, &
    1.0000000000000000143_wp, &
    1.0000000000000000013_wp, &
    1.0000000000000000006_wp, &
    1.0_wp, &
    9.9999999999999997218e-1_wp, &
    9.999999999999999406e-1_wp, &
    9.9999999999999993228e-1_wp, &
    9.9999999999999988358e-1_wp, &
    9.9999999999999982722e-1_wp, &
    9.9999999999999982655e-1_wp, &
    9.9999999999999978027e-1_wp, &
    9.9999999999999977703e-1_wp, &
    9.9999999999999976143e-1_wp, &
    9.9999999999999975659e-1_wp, &
    9.999999999999997011e-1_wp, &
    9.9999999999999966059e-1_wp, &
    9.9999999999999962082e-1_wp, &
    7.4050344347363499591e-1_wp, &
    0.0_wp ]
  real(wp), parameter :: d2(40) = [ &
    1.0_wp, &
    -1e-21_wp, &
    0.001_wp, &
    -1e-24_wp, &
    1e-06_wp, &
    -1e-27_wp, &
    1e-09_wp, &
    -1e-30_wp, &
    1e-12_wp, &
    -1e-33_wp, &
    1e-15_wp, &
    -1e-36_wp, &
    0.0_wp, &
    -1.0_wp, &
    1e-21_wp, &
    -0.001_wp, &
    1e-24_wp, &
    -1e-06_wp, &
    1e-27_wp, &
    -1e-09_wp, &
    1e-30_wp, &
    -1e-12_wp, &
    1e-33_wp, &
    -1e-15_wp, &
    1e-36_wp, &
    -1e-18_wp, &
    1.0_wp, &
    -1e-21_wp, &
    0.0_wp, &
    -1e-24_wp, &
    1e-06_wp, &
    -1e-27_wp, &
    1e-09_wp, &
    -1e-30_wp, &
    1e-12_wp, &
    -1e-33_wp, &
    1e-15_wp, &
    -1e-36_wp, &
    1e-18_wp, &
    -1.0_wp ]
  real(wp), parameter :: e2(39) = [ &
    1.5_wp, &
    0.00015000000000000001_wp, &
    1.5000000000000002e-08_wp, &
    1.5e-12_wp, &
    1.5e-16_wp, &
    0.015_wp, &
    1.5e-06_wp, &
    1.5e-10_wp, &
    1.5e-14_wp, &
    1.5_wp, &
    0.00015000000000000001_wp, &
    1.5000000000000002e-08_wp, &
    1.5e-12_wp, &
    1.5e-16_wp, &
    0.015_wp, &
    1.5e-06_wp, &
    1.5e-10_wp, &
    1.5e-14_wp, &
    1.5_wp, &
    0.0_wp, &
    1.5000000000000002e-08_wp, &
    1.5e-12_wp, &
    1.5e-16_wp, &
    0.015_wp, &
    1.5e-06_wp, &
    1.5e-10_wp, &
    1.5e-14_wp, &
    1.5_wp, &
    0.00015000000000000001_wp, &
    1.5000000000000002e-08_wp, &
    1.5e-12_wp, &
    1.5e-16_wp, &
    0.015_wp, &
    1.5e-06_wp, &
    1.5e-10_wp, &
    1.5e-14_wp, &
    1.5_wp, &
    0.00015000000000000001_wp, &
    1.5000000000000002e-08_wp ]
  real(wp), parameter :: s2(40) = [ &
    1.8027756377319946466_wp, &
    1.5000000000000000003_wp, &
    1.5_wp, &
    1.5_wp, &
    1.5_wp, &
    1.0000000000000001125_wp, &
    1.0_wp, &
    1.0_wp, &
    1.5033296378704031667e-2_wp, &
    1.5000000000000033333e-2_wp, &
    1.5000000000000033333e-2_wp, &
    1.5e-2_wp, &
    1.0111874209166413986e-3_wp, &
    1.5000000000000001e-4_wp, &
    1.5000000000000001e-4_wp, &
    1.5000000000000001e-4_wp, &
    1.5000000000003333333e-6_wp, &
    1.5e-6_wp, &
    1.4999999999999966667e-6_wp, &
    1.4966777367519476092e-6_wp, &
    1.0001124936737114344e-6_wp, &
    1.0000000112500000492e-6_wp, &
    1.000000000001125e-6_wp, &
    1.500000003333333563e-8_wp, &
    1.5000000000000002e-8_wp, &
    2.2251067937142408738e-9_wp, &
    1.5000333329633045043e-10_wp, &
    1.4999999999996666667e-10_wp, &
    1.4999999966666666444e-12_wp, &
    2.2497469177043067664e-14_wp, &
    1.5e-14_wp, &
    1.4999666677774033308e-14_wp, &
    1.5e-16_wp, &
    1.4999999999999966667e-16_wp, &
    2.249999974687500174e-18_wp, &
    2.24999999999746875e-22_wp, &
    2.25e-24_wp, &
    2.25e-28_wp, &
    0.0_wp, &
    0.0_wp ]
  integer :: failures

  failures = 0
  call check('companion matrix, UPLO=U', 'U', n1, d1, e1, s1)
  call check('companion matrix, UPLO=L', 'L', n1, d1, e1, s1)
  call check('graded with zeros, UPLO=U', 'U', n2, d2, e2, s2)
  call check('graded with zeros, UPLO=L', 'L', n2, d2, e2, s2)
  if (failures /= 0) then
    write(*,'(a,i0,a)') ' DBDSDC relative accuracy: ', failures, ' check(s) FAILED'
    stop 1
  end if
  write(*,'(a)') ' DBDSDC relative accuracy: all checks passed'

contains

  subroutine check(label, uplo, n, d0, e0, sref)
    character(*), intent(in) :: label
    character, intent(in) :: uplo
    integer, intent(in) :: n
    real(wp), intent(in) :: d0(n), e0(n-1), sref(n)
    real(wp), parameter :: thresh = 30.0_wp
    real(wp) :: d(n), e(n), dn(n), en(n), u(n,n), vt(n,n), b(n,n), r(n,n)
    real(wp) :: q(1), work(3*n*n+4*n), eps, bnorm, relerr, agree, resid, orth, ulp
    integer :: iq(1), iwork(8*n), info, infon, i, j
    external :: dbdsdc

    eps = epsilon(1.0_wp)
    ulp = n*eps
    dn = d0; en = 0; en(1:n-1) = e0
    call dbdsdc(uplo, 'N', n, dn, en, u, 1, vt, 1, q, iq, work, iwork, infon)
    d = d0; e = 0; e(1:n-1) = e0
    call dbdsdc(uplo, 'I', n, d, e, u, n, vt, n, q, iq, work, iwork, info)

    b = 0
    do i = 1, n
      b(i,i) = d0(i)
      if (i < n) then
        if (uplo == 'U') then
          b(i,i+1) = e0(i)
        else
          b(i+1,i) = e0(i)
        end if
      end if
    end do
    bnorm = maxval(abs(b))

    relerr = 0; agree = 0
    do i = 1, n
      if (sref(i) == 0) then
        relerr = max(relerr, abs(d(i))/(bnorm*ulp))
      else
        relerr = max(relerr, abs(d(i)-sref(i))/(sref(i)*ulp))
      end if
      if (dn(i) /= 0) then
        agree = max(agree, abs(d(i)-dn(i))/(dn(i)*ulp))
      else
        agree = max(agree, abs(d(i))/(bnorm*ulp))
      end if
    end do
    do j = 1, n
      r(:,j) = u(:,j)*d(j)
    end do
    r = b - matmul(r, vt)
    resid = maxval(abs(r))/(bnorm*ulp)
    r = matmul(transpose(u), u)
    do i = 1, n
      r(i,i) = r(i,i) - 1
    end do
    orth = maxval(abs(r))
    r = matmul(vt, transpose(vt))
    do i = 1, n
      r(i,i) = r(i,i) - 1
    end do
    orth = max(orth, maxval(abs(r)))/ulp

    if (info /= 0 .or. infon /= 0 .or. relerr > thresh .or. agree > thresh &
        .or. resid > thresh .or. orth > thresh) then
      failures = failures + 1
      write(*,'(a,a)') ' FAILED: ', label
    else
      write(*,'(a,a)') ' passed: ', label
    end if
    write(*,'(a,i0,a,i0,4(a,es9.2))') '   INFO=', info, ' INFO(N)=', infon, &
      '  rel.err/(n eps)=', relerr, '  vs COMPQ=N=', agree, &
      '  resid=', resid, '  orth=', orth
  end subroutine check

end program test_dbdsdc_relative_accuracy
