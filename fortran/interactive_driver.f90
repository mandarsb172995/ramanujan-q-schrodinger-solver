program interactive_driver
  use, intrinsic :: iso_fortran_env, only: qp => real128
  use q_lentz_kernel, only: evaluate_characteristic_qp
  implicit none

  real(qp) :: q, r_min, r_max, z_val, e_low, e_high, e_mid, f_low, f_mid, f_high
  real(qp), allocatable :: r(:), v_eff(:)
  integer :: n_steps, n_tot, i, m, iter

  print *, "=== Fortran IEEE-real128 Interactive q-Schrodinger Solver ==="

  q     = read_bounded_qp("Enter grid ratio q between 0.50 and 0.99999:", 0.50_qp, 0.99999_qp)
  r_min = read_bounded_qp("Enter r_min between 1e-8 and 1.0:", 1.0e-8_qp, 1.0_qp)
  r_max = read_bounded_qp("Enter r_max between 10.0 and 1e6:", 10.0_qp, 1.0e6_qp)
  z_val = read_bounded_qp("Enter Coulomb charge Z between 0.1 and 100.0:", 0.1_qp, 100.0_qp)
  e_low = read_bounded_qp("Enter lower energy bound E_low between -1000.0 and -1e-6:", -1000.0_qp, -1.0e-6_qp)
  e_high = read_bounded_qp("Enter upper energy bound E_high (> E_low and < 0):", e_low + 1.0e-12_qp, -1.0e-15_qp)

  n_steps = ceiling(log(r_min / r_max) / log(q))
  n_tot = n_steps + 1
  allocate(r(n_tot), v_eff(n_tot))

  do i = 1, n_tot
    r(i) = r_max * (q ** (i - 1))
    v_eff(i) = -z_val / r(i)
  end do

  m = max(3, min(n_tot - 3, n_tot / 2))
  f_low  = evaluate_characteristic_qp(e_low,  r, q, v_eff, m)
  f_high = evaluate_characteristic_qp(e_high, r, q, v_eff, m)

  if (f_low * f_high > 0.0_qp) then
    print *, "[Error] No sign change in specified energy bracket."
    stop 1
  end if

  ! 100-iteration quad-precision bisection (~30 digits of accuracy)
  do iter = 1, 100
    e_mid = 0.5_qp * (e_low + e_high)
    f_mid = evaluate_characteristic_qp(e_mid, r, q, v_eff, m)
    if (f_low * f_mid <= 0.0_qp) then
      e_high = e_mid
      f_high = f_mid
    else
      e_low = e_mid
      f_low = f_mid
    end if
  end do

  print *, "Grid Nodes N =", n_tot
  print *, "Quad-Precision Eigenvalue E =", 0.5_qp * (e_low + e_high)

contains

  function read_bounded_qp(prompt, low, high) result(val)
    character(len=*), intent(in) :: prompt
    real(qp), intent(in) :: low, high
    real(qp) :: val
    integer :: ios

    do
      write(*, '(A, 1X)', advance='no') prompt
      read(*, *, iostat=ios) val
      if (ios == 0 .and. val >= low .and. val <= high) return
      print *, "  [Invalid Input] Value must lie between", low, "and", high
    end do
  end function read_bounded_qp

end program interactive_driver
