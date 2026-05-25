module convection_mod
  implicit none

contains

  ! 2D Laplacian 
  subroutine laplacian_2d(T, h, lap)
    real(8), intent(in)  :: T(:,:), h
    real(8), intent(out) :: lap(size(T,1), size(T,2))
    integer :: i, k, nx, nz
    nx = size(T,1);  nz = size(T,2)
    lap = 0.0d0
    do k = 2, nz-1
      do i = 2, nx-1
        lap(i,k) = (T(i+1,k)+T(i-1,k)+T(i,k+1)+T(i,k-1)-4.0d0*T(i,k)) / (h*h)
      end do
    end do
  end subroutine laplacian_2d

 
  ! Upstream advection: v . grad(T)
  
  subroutine advection_upstream(T, u, w, h, adv)
    real(8), intent(in)  :: T(:,:), u(:,:), w(:,:), h
    real(8), intent(out) :: adv(size(T,1), size(T,2))
    integer :: i, k, nx, nz
    nx = size(T,1);  nz = size(T,2)
    adv = 0.0d0
    do k = 2, nz-1
      do i = 2, nx-1
        ! x-direction upstream
        if (u(i,k) > 0.0d0) then
          adv(i,k) = adv(i,k) + u(i,k)*(T(i,k)-T(i-1,k))/h
        else
          adv(i,k) = adv(i,k) + u(i,k)*(T(i+1,k)-T(i,k))/h
        end if
        ! z-direction upstream
        if (w(i,k) > 0.0d0) then
          adv(i,k) = adv(i,k) + w(i,k)*(T(i,k)-T(i,k-1))/h
        else
          adv(i,k) = adv(i,k) + w(i,k)*(T(i,k+1)-T(i,k))/h
        end if
      end do
    end do
  end subroutine advection_upstream

  
  ! Velocities from stream function (centered differences)
  
  subroutine velocities_from_psi(psi, h, u, w)
    real(8), intent(in)  :: psi(:,:), h
    real(8), intent(out) :: u(size(psi,1), size(psi,2))
    real(8), intent(out) :: w(size(psi,1), size(psi,2))
    integer :: i, k, nx, nz
    nx = size(psi,1);  nz = size(psi,2)
    u = 0.0d0;  w = 0.0d0
    do k = 2, nz-1
      do i = 2, nx-1
        u(i,k) =  (psi(i,k+1) - psi(i,k-1)) / (2.0d0*h)   !  dpsi/dz
        w(i,k) = -(psi(i+1,k) - psi(i-1,k)) / (2.0d0*h)   ! -dpsi/dx
      end do
    end do
  end subroutine velocities_from_psi

  
  ! x-derivative of T: dT/dx (centered differences)
  
  subroutine dTdx(T, h, dTdx_out)
    real(8), intent(in)  :: T(:,:), h
    real(8), intent(out) :: dTdx_out(size(T,1), size(T,2))
    integer :: i, k, nx, nz
    nx = size(T,1);  nz = size(T,2)
    dTdx_out = 0.0d0
    do k = 1, nz
      do i = 2, nx-1
        dTdx_out(i,k) = (T(i+1,k) - T(i-1,k)) / (2.0d0*h)
      end do
    end do
  end subroutine dTdx

end module convection_mod