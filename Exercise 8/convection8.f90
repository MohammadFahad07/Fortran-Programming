program convection8
  use poisson_mod
  use convection_mod
  implicit none

  ! --- Namelist parameters ---
  integer  :: nx, nz, T_ini_type
  real(8)  :: Pr, a_diff, a_adv, total_time, max_err, Ra

  namelist /INPUTS/ Pr, nx, nz, a_diff, a_adv, total_time, &
                    max_err, Ra, T_ini_type

  ! --- Arrays ---
  real(8), allocatable :: T(:,:), omega(:,:), psi(:,:)
  real(8), allocatable :: u(:,:), w(:,:)
  real(8), allocatable :: lap_T(:,:), adv_T(:,:)
  real(8), allocatable :: lap_om(:,:), adv_om(:,:)
  real(8), allocatable :: dTx(:,:), rhs(:,:)

  ! --- Scalars ---
  real(8) :: h, dt, vmax, time, xmax, pi
  real(8) :: res_rms, f_rms, x, z
  integer :: i, k, nsteps_done

  
  ! --- Read namelist ---
  open(unit=10, file="params.nml", status="old", action="read")
  read(10, nml=INPUTS, end=99, err=99)
  99 close(10)

  print *, "=== Exercise 8: Finite Prandtl Convection ==="
  print *, "Pr=", Pr, " Ra=", Ra
  print *, "nx=", nx, " nz=", nz
  print *, "T_ini_type=", T_ini_type

  pi   = 3.14159265358979d0
  h    = 1.0d0 / (nz - 1.0d0)
  xmax = (nx - 1.0d0) * h
  time = 0.0d0

  ! --- Allocate ---
  allocate(T(nx,nz), omega(nx,nz), psi(nx,nz))
  allocate(u(nx,nz), w(nx,nz))
  allocate(lap_T(nx,nz), adv_T(nx,nz))
  allocate(lap_om(nx,nz), adv_om(nx,nz))
  allocate(dTx(nx,nz), rhs(nx,nz))

  ! --- Initialize T ---
  if (T_ini_type == 1) then
    ! Cosine: T = 0.5*(1 + cos(3*pi*x/xmax))
    do k = 1, nz
      do i = 1, nx
        x = (i-1) * h
        T(i,k) = 0.5d0 * (1.0d0 + cos(3.0d0*pi*x/xmax))
      end do
    end do
  else
    call random_number(T)
  end if

  ! --- Boundary conditions on T ---
  T(:,1)  = 1.0d0
  T(:,nz) = 0.0d0
  T(1,:)  = T(2,:)
  T(nx,:) = T(nx-1,:)

  ! --- Initialize omega and psi = 0 ---
  omega = 0.0d0
  psi   = 0.0d0

  print *, "h=", h, "  xmax=", xmax

  ! --- Open binary output file ---
  open(unit=20, file="output_conv8.bin", status="replace", &
       form="unformatted", access="stream")

  ! --- Write initial T ---
  write(20) T

  ! ============================================================
  ! Time integration loop
  ! ============================================================
  nsteps_done = 0

  do while (time < total_time)

    ! --- Step 1: Solve nabla^2(psi) = -omega ---
    psi = 0.0d0
    rhs = -omega

    f_rms = sqrt(sum(rhs**2) / real(nx*nz, 8))
    if (f_rms < 1.0d-15) f_rms = 1.0d-15
    res_rms = huge(1.0d0)
    do while (res_rms > max_err * f_rms)
      res_rms = Vcycle_2DPoisson(psi, rhs, h, 1.0d0)
    end do
    psi(1,:)=0.0d0; psi(nx,:)=0.0d0
    psi(:,1)=0.0d0; psi(:,nz)=0.0d0

    ! --- Step 2: Velocities from psi ---
    call velocities_from_psi(psi, h, u, w)

    ! --- Step 3: Time step ---
    vmax = maxval(sqrt(u**2 + w**2))
    if (vmax < 1.0d-10) vmax = 1.0d-10
    dt = min(a_diff * h**2 / max(1.0d0, Pr), &
             a_adv  * h   / vmax)

    ! Don't overshoot total_time
    if (time + dt > total_time) dt = total_time - time

    ! --- Step 4: Ra * dT/dx ---
    call dTdx(T, h, dTx)

    ! --- Step 5: Laplacian and advection of T ---
    call laplacian_2d(T, h, lap_T)
    call advection_upstream(T, u, w, h, adv_T)

    ! --- Step 6: Laplacian and advection of omega ---
    call laplacian_2d(omega, h, lap_om)
    call advection_upstream(omega, u, w, h, adv_om)

    ! --- Step 7: Forward Euler time integration ---

    ! Equation 1: (1/Pr) * (d_omega/dt + v.grad(omega)) = lap(omega) + Ra*dT/dx
    ! => d_omega/dt = Pr * (lap(omega) + Ra*dT/dx) - v.grad(omega)
    omega = omega + dt * (Pr * (lap_om + Ra * dTx) - adv_om)

    ! Equation 3: dT/dt + v.grad(T) = lap(T)
    T = T + dt * (lap_T - adv_T)

    ! --- Step 8: Boundary conditions ---
    ! T
    T(:,1)  = 1.0d0
    T(:,nz) = 0.0d0
    T(1,:)  = T(2,:)
    T(nx,:) = T(nx-1,:)

    ! omega and psi = 0 at all boundaries
    omega(1,:)=0.0d0; omega(nx,:)=0.0d0
    omega(:,1)=0.0d0; omega(:,nz)=0.0d0

    time = time + dt
    nsteps_done = nsteps_done + 1

    if (mod(nsteps_done, 100) == 0) then
      print '(A,I6,A,F10.6,A,ES10.3)', &
        "  step=", nsteps_done, "  time=", time, "  dt=", dt
    end if

  end do

  print *, "Done! steps=", nsteps_done, "  final time=", time

  ! --- Write final T ---
  write(20) T
  close(20)
  print *, "Binary output written to output_conv8.bin"

  deallocate(T, omega, psi, u, w)
  deallocate(lap_T, adv_T, lap_om, adv_om, dTx, rhs)

end program convection8