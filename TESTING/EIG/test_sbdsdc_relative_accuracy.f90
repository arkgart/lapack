! Relative accuracy of the singular values computed by SBDSDC with
! COMPQ = 'I' (issue #316).  Divide and conquer alone resolves singular
! values only to O(EPS*norm(B)); with COMPQ = 'N' the values come from
! dqds and have high relative accuracy.  The two must agree, and both
! must match exact singular values to high relative accuracy.
!
! Matrix 1 is the bidiagonal produced by SGEBRD from the EigTool
! companion matrix of issue #316 (N = 26).  Matrix 2 is a graded
! bidiagonal with exact zeros on the diagonal and the off-diagonal.
! Reference values were computed in 450-digit arithmetic.  Each matrix
! is tested as upper and as lower bidiagonal.
program test_sbdsdc_relative_accuracy
  use, intrinsic :: iso_fortran_env, only: wp => real32
  implicit none
  integer, parameter :: n1 = 26, n2 = 40
  real(wp), parameter :: d1(26) = [ &
    -1.00000000000000000e+00_wp, &
    4.56198421799982931e+26_wp, &
    -9.88371968269348145e-01_wp, &
    -9.99999880790710449e-01_wp, &
    -1.00000011920928955e+00_wp, &
    -9.99999880790710449e-01_wp, &
    1.00000000000000000e+00_wp, &
    -9.99999880790710449e-01_wp, &
    -1.00000000000000000e+00_wp, &
    -9.99999940395355225e-01_wp, &
    -9.99999880790710449e-01_wp, &
    9.99999940395355225e-01_wp, &
    9.99999880790710449e-01_wp, &
    1.00000000000000000e+00_wp, &
    -1.00000000000000000e+00_wp, &
    9.99999880790710449e-01_wp, &
    9.99999821186065674e-01_wp, &
    9.99999880790710449e-01_wp, &
    -9.99999940395355225e-01_wp, &
    1.00000011920928955e+00_wp, &
    -9.99999880790710449e-01_wp, &
    -1.00000011920928955e+00_wp, &
    9.99999821186065674e-01_wp, &
    1.00000000000000000e+00_wp, &
    -1.00000000000000000e+00_wp, &
    0.00000000000000000e+00_wp ]
  real(wp), parameter :: e1(25) = [ &
    -4.03291573376593598e+26_wp, &
    -1.52055934071540833e-01_wp, &
    1.08408473309395958e-08_wp, &
    -2.59280330539013448e-08_wp, &
    9.90481030527234907e-09_wp, &
    1.19212927529588342e-07_wp, &
    1.86271620350453304e-09_wp, &
    -1.85919013517832354e-09_wp, &
    1.04783715926259902e-07_wp, &
    -8.75445635983851389e-08_wp, &
    5.93606830356918636e-10_wp, &
    -6.13233481772113009e-08_wp, &
    -9.31350996324908920e-10_wp, &
    -3.63727004071279225e-08_wp, &
    -2.32837749081227230e-10_wp, &
    -8.29459223528061784e-10_wp, &
    -2.08151050173910335e-07_wp, &
    -1.45519152283668518e-11_wp, &
    -5.34132904572715006e-10_wp, &
    4.66569949342243717e-10_wp, &
    -3.81591558351601634e-09_wp, &
    -1.00624284016248566e-07_wp, &
    -2.79396772384643555e-09_wp, &
    0.00000000000000000e+00_wp, &
    0.00000000000000000e+00_wp ]
  real(wp), parameter :: s1(26) = [ &
    6.0890154640086398759e+26_wp, &
    1.0000001274885514481_wp, &
    1.0000001200306102224_wp, &
    1.0000001192099162758_wp, &
    1.00000007529072572_wp, &
    1.000000033898171721_wp, &
    1.0000000246580080308_wp, &
    1.0000000181872649705_wp, &
    1.0000000000097551786_wp, &
    1.0_wp, &
    9.9999998181510129729e-1_wp, &
    9.9999995924764587273e-1_wp, &
    9.9999995335265216793e-1_wp, &
    9.9999994039495465905e-1_wp, &
    9.9999993435676526208e-1_wp, &
    9.9999988079059404869e-1_wp, &
    9.9999988078346023831e-1_wp, &
    9.9999988077752267584e-1_wp, &
    9.9999987994793764075e-1_wp, &
    9.9999986783334944355e-1_wp, &
    9.9999985601359006776e-1_wp, &
    9.9999985293619645463e-1_wp, &
    9.9999981291001105414e-1_wp, &
    9.9999974272914277077e-1_wp, &
    7.405034538937547875e-1_wp, &
    0.0_wp ]
  real(wp), parameter :: d2(40) = [ &
    1.0_wp, &
    -9.999999974752427e-07_wp, &
    9.999999960041972e-13_wp, &
    -0.0010000000474974513_wp, &
    9.999999717180685e-10_wp, &
    -1.0_wp, &
    9.999999974752427e-07_wp, &
    -9.999999960041972e-13_wp, &
    0.0010000000474974513_wp, &
    -9.999999717180685e-10_wp, &
    1.0_wp, &
    -9.999999974752427e-07_wp, &
    0.0_wp, &
    -0.0010000000474974513_wp, &
    9.999999717180685e-10_wp, &
    -1.0_wp, &
    9.999999974752427e-07_wp, &
    -9.999999960041972e-13_wp, &
    0.0010000000474974513_wp, &
    -9.999999717180685e-10_wp, &
    1.0_wp, &
    -9.999999974752427e-07_wp, &
    9.999999960041972e-13_wp, &
    -0.0010000000474974513_wp, &
    9.999999717180685e-10_wp, &
    -1.0_wp, &
    9.999999974752427e-07_wp, &
    -9.999999960041972e-13_wp, &
    0.0_wp, &
    -9.999999717180685e-10_wp, &
    1.0_wp, &
    -9.999999974752427e-07_wp, &
    9.999999960041972e-13_wp, &
    -0.0010000000474974513_wp, &
    9.999999717180685e-10_wp, &
    -1.0_wp, &
    9.999999974752427e-07_wp, &
    -9.999999960041972e-13_wp, &
    0.0010000000474974513_wp, &
    -9.999999717180685e-10_wp ]
  real(wp), parameter :: e2(39) = [ &
    1.5_wp, &
    0.001500000013038516_wp, &
    1.500000053056283e-06_wp, &
    1.500000013088254e-09_wp, &
    1.5_wp, &
    0.001500000013038516_wp, &
    1.500000053056283e-06_wp, &
    1.500000013088254e-09_wp, &
    1.5_wp, &
    0.001500000013038516_wp, &
    1.500000053056283e-06_wp, &
    1.500000013088254e-09_wp, &
    1.5_wp, &
    0.001500000013038516_wp, &
    1.500000053056283e-06_wp, &
    1.500000013088254e-09_wp, &
    1.5_wp, &
    0.001500000013038516_wp, &
    1.500000053056283e-06_wp, &
    0.0_wp, &
    1.5_wp, &
    0.001500000013038516_wp, &
    1.500000053056283e-06_wp, &
    1.500000013088254e-09_wp, &
    1.5_wp, &
    0.001500000013038516_wp, &
    1.500000053056283e-06_wp, &
    1.500000013088254e-09_wp, &
    1.5_wp, &
    0.001500000013038516_wp, &
    1.500000053056283e-06_wp, &
    1.500000013088254e-09_wp, &
    1.5_wp, &
    0.001500000013038516_wp, &
    1.500000053056283e-06_wp, &
    1.500000013088254e-09_wp, &
    1.5_wp, &
    0.001500000013038516_wp, &
    1.500000053056283e-06_wp ]
  real(wp), parameter :: s2(40) = [ &
    1.8027758297436861743_wp, &
    1.8027758297436861743_wp, &
    1.8027756377321866583_wp, &
    1.8027756377321866583_wp, &
    1.5000003333336612947_wp, &
    1.5000003333336612947_wp, &
    1.5000003333333279616_wp, &
    1.5000000000003333333_wp, &
    1.5000000000003333333_wp, &
    1.5000000000000000003_wp, &
    1.0000011250005117422_wp, &
    1.0000011250005117422_wp, &
    1.0000000000011250012_wp, &
    1.0000000000011250012_wp, &
    1.8027758669392496954e-3_wp, &
    1.8027758669392496954e-3_wp, &
    1.5000001156024538851e-3_wp, &
    1.5000001156024538851e-3_wp, &
    1.4999996797052592154e-3_wp, &
    1.4999996797052592154e-3_wp, &
    1.2480757200417063951e-3_wp, &
    1.2480757200417063951e-3_wp, &
    1.0000011724979696342e-3_wp, &
    1.0000011724979696342e-3_wp, &
    1.4999995715747308183e-6_wp, &
    1.4999995715747308183e-6_wp, &
    1.2480757384356996223e-6_wp, &
    1.2480757384356996223e-6_wp, &
    1.0000036537062950621e-6_wp, &
    1.000003653706295061e-6_wp, &
    1.5000000130879206662e-9_wp, &
    1.4999998279024428495e-9_wp, &
    3.3749840500887459662e-12_wp, &
    3.3749837167577803121e-12_wp, &
    2.2499974914883547375e-12_wp, &
    2.2499974914883547375e-12_wp, &
    2.2500000992132944506e-15_wp, &
    2.2500000992132944506e-15_wp, &
    0.0_wp, &
    0.0_wp ]
  integer :: failures

  failures = 0
  call check('companion matrix, UPLO=U', 'U', n1, d1, e1, s1)
  call check('companion matrix, UPLO=L', 'L', n1, d1, e1, s1)
  call check('graded with zeros, UPLO=U', 'U', n2, d2, e2, s2)
  call check('graded with zeros, UPLO=L', 'L', n2, d2, e2, s2)
  if (failures /= 0) then
    write(*,'(a,i0,a)') ' SBDSDC relative accuracy: ', failures, ' check(s) FAILED'
    stop 1
  end if
  write(*,'(a)') ' SBDSDC relative accuracy: all checks passed'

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
    external :: sbdsdc

    eps = epsilon(1.0_wp)
    ulp = n*eps
    dn = d0; en = 0; en(1:n-1) = e0
    call sbdsdc(uplo, 'N', n, dn, en, u, 1, vt, 1, q, iq, work, iwork, infon)
    d = d0; e = 0; e(1:n-1) = e0
    call sbdsdc(uplo, 'I', n, d, e, u, n, vt, n, q, iq, work, iwork, info)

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

end program test_sbdsdc_relative_accuracy
