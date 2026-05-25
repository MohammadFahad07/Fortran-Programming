module poisson_mod
  implicit none

contains

  function iteration_2DPoisson(u, f, h, alpha) result(res_rms)
    implicit none
    real(8), intent(inout) :: u(:,:)
    real(8), intent(in)    :: f(:,:), h, alpha
    real(8)                :: res_rms
    integer :: i, k, nx, nz
    real(8) :: R, sum_sq, lap
    nx = size(u,1);  nz = size(u,2)
    sum_sq = 0.0d0
    do k = 2, nz-1
      do i = 2, nx-1
        lap = (u(i+1,k)+u(i-1,k)+u(i,k+1)+u(i,k-1)-4.0d0*u(i,k)) / (h*h)
        R = f(i,k) - lap
        u(i,k) = u(i,k) - alpha * R * h*h / 4.0d0
        sum_sq = sum_sq + R*R
      end do
    end do
    res_rms = sqrt(sum_sq / real((nx-2)*(nz-2),8))
  end function iteration_2DPoisson


  subroutine residue_2DPoisson(u, f, h, res)
    implicit none
    real(8), intent(in)  :: u(:,:), f(:,:), h
    real(8), intent(out) :: res(size(u,1), size(u,2))
    integer :: i, k, nx, nz
    real(8) :: lap
    nx = size(u,1);  nz = size(u,2)
    res = 0.0d0
    do k = 2, nz-1
      do i = 2, nx-1
        lap = (u(i+1,k)+u(i-1,k)+u(i,k+1)+u(i,k-1)-4.0d0*u(i,k)) / (h*h)
        res(i,k) = f(i,k) - lap
      end do
    end do
  end subroutine residue_2DPoisson


  subroutine restrict(fine, coarse)
    implicit none
    real(8), intent(in)  :: fine(:,:)
    real(8), intent(out) :: coarse(:,:)
    integer :: i, k, nxc, nzc
    nxc = size(coarse,1);  nzc = size(coarse,2)
    do k = 1, nzc
      do i = 1, nxc
        coarse(i,k) = fine(2*i-1, 2*k-1)
      end do
    end do
  end subroutine restrict


  subroutine prolongate(coarse, fine)
    implicit none
    real(8), intent(in)  :: coarse(:,:)
    real(8), intent(out) :: fine(:,:)
    integer :: i, k, nxc, nzc
    nxc = size(coarse,1);  nzc = size(coarse,2)
    fine = 0.0d0
    do k = 1, nzc
      do i = 1, nxc
        fine(2*i-1, 2*k-1) = coarse(i,k)
      end do
    end do
    do k = 1, nzc
      do i = 1, nxc-1
        fine(2*i, 2*k-1) = 0.5d0*(coarse(i,k)+coarse(i+1,k))
      end do
    end do
    do k = 1, nzc-1
      do i = 1, nxc
        fine(2*i-1, 2*k) = 0.5d0*(coarse(i,k)+coarse(i,k+1))
      end do
    end do
    do k = 1, nzc-1
      do i = 1, nxc-1
        fine(2*i, 2*k) = 0.25d0*(coarse(i,k)+coarse(i+1,k) &
                                 +coarse(i,k+1)+coarse(i+1,k+1))
      end do
    end do
  end subroutine prolongate


  recursive function Vcycle_2DPoisson(u, f, h, alpha) result(res_rms)
    implicit none
    real(8), intent(inout) :: u(:,:)
    real(8), intent(in)    :: f(:,:), h, alpha
    real(8)                :: res_rms
    integer :: nx, nz, nxc, nzc, i
    real(8), allocatable :: res_f(:,:), corr_f(:,:)
    real(8), allocatable :: res_c(:,:), corr_c(:,:)
    nx = size(u,1);  nz = size(u,2)
    nxc = (nx+1)/2;  nzc = (nz+1)/2
    if (min(nx,nz) > 5) then
      allocate(res_f(nx,nz), corr_f(nx,nz))
      allocate(res_c(nxc,nzc), corr_c(nxc,nzc))
      res_rms = iteration_2DPoisson(u, f, h, alpha)
      res_rms = iteration_2DPoisson(u, f, h, alpha)
      call residue_2DPoisson(u, f, h, res_f)
      call restrict(res_f, res_c)
      corr_c = 0.0d0
      res_rms = Vcycle_2DPoisson(corr_c, res_c, h*2.0d0, alpha)
      call prolongate(corr_c, corr_f)
      u = u + corr_f
      res_rms = iteration_2DPoisson(u, f, h, alpha)
      res_rms = iteration_2DPoisson(u, f, h, alpha)
      deallocate(res_f, corr_f, res_c, corr_c)
    else
      do i = 1, 100
        res_rms = iteration_2DPoisson(u, f, h, alpha)
      end do
    end if
  end function Vcycle_2DPoisson

end module poisson_mod