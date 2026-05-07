! Martin Karp 13/3-2023
! updated initial condition Philipp Schlatter 09/07/2024
! updated initial condition Marlene Ziegler 07/05/2026
module user
  use neko
  implicit none

contains

  ! Register user defined functions (see user_intf.f90)
  subroutine user_setup(user)
    type(user_t), intent(inout) :: user
    user%initial_conditions => initial_conditions
    user%mesh_setup => user_mesh_scale
  end subroutine user_setup

  ! Rescale mesh, we create a mesh with some refinement close to the wall.
  ! initial mesh: 0..4, -1..1, 0..1.5
  ! mesh size (4*pi,2*delta,4/3*pi)
  ! New mesh can easily be genreated with genmeshbox
  ! OBS refinement is not smooth and the constant values are a bit ad hoc.
  ! Stats converge close to reference DNS
  
  subroutine user_mesh_scale(msh, time)
    type(mesh_t), intent(inout) :: msh
    type(time_state_t), intent(in) :: time

    integer :: i, p, nvert
    real(kind=rp) :: y
    integer :: el_in_y
    integer :: ymax
    real(kind=rp) :: y_shift
    real(kind=rp) :: gamma
    
    
    ! mesh for Schlatter and Orlu, JFM, 2010 can be generated using: 
    !                   genmeshbox 0.0 1950.0 0.0 65.0 0.0 78.0 1152 64 112 .false. .false. .true.
    ymax = 1 
    el_in_y = 21 

    ! manually adjusted parameters for the stretching function
    y_shift = 0   ! -1 means half channel. can use -.5 < values < -1 if want finer grid on top boundary. gamma=-.5 becomes channel.
    gamma = 1.9_rp    ! Diese Parameter gelten nur für halbe Channelhöhe, wie anpassen für ganze Channelhöhe?
  
    ! tanh stretching 
    nvert = size(msh%points)
    do i = 1, nvert
       y = msh%points(i)%x(2) 
       y = y / ymax + y_shift
       y = ymax * &
        (tanh(gamma*y)-tanh(gamma*y_shift)) / &
        (tanh(gamma*(1+y_shift))-tanh(gamma*y_shift))
       msh%points(i)%x(2) = y
    end do

  end subroutine user_mesh_scale

  ! User defined initial condition
  subroutine initial_conditions(scheme_name, fields)
    character(len=*), intent(in) :: scheme_name
    type(field_list_t), intent(inout) :: fields
    real(kind=rp) :: uvw(3), x, y, z
    type (field_t), pointer :: u, v, w
    integer :: i

    if (scheme_name .eq. 'fluid') then
       u => fields%get("u")
       v => fields%get("v")
       w => fields%get("w")

       do i = 1, u%size() 
          x = u%dof%x(i,1,1,1) 
          y = u%dof%y(i,1,1,1) 
          z = u%dof%z(i,1,1,1)

          if (abs(y - 1.0_rp) < 1e-10_rp .or. abs(y + 1.0_rp) < 1.0e-10_rp ) then
            u%x(i,1,1,1) = 0 
            v%x(i,1,1,1) = 0
            w%x(i,1,1,1) = 0

          else 
            uvw = channel_ic(x, y, z) 

            u%x(i,1,1,1) = uvw(1) 
            v%x(i,1,1,1) = uvw(2)
            w%x(i,1,1,1) = uvw(3)
          
          end if
       end do
    end if
  end subroutine initial_conditions

  function channel_ic(x, y, z) result(uvw)
    real(kind=rp) :: x, y, z
    real(kind=rp) :: uvw(3)
    real(kind=rp) :: ux, uy, uz, eps, Re_tau, yp, Re_b, alpha, beta
    real(kind=rp) :: C, k, kx, kz, eps1, ran

    real(kind=rp) :: llx, llz

    llx = 4.*pi
    llz = 4./3.*pi

    Re_tau = 180
    C = 5.17
    k = 0.41
    Re_b = 2800

    yp = (1-y)*Re_tau
    if (y .lt. 0) yp = (1+y)*Re_tau

    ! Reichardt function
    ! ux = 1/k*log(1.0+k*yp) + (C - (1.0/k)*log(k)) * &
    !     (1.0 - exp(-yp/11.0) - yp/11*exp(-yp/3.0))
    ! ux = ux * Re_tau/Re_b

    ! actually, sometimes one may not use the turbulent profile, but
    ! rather the parabolic lamianr one
    ux = 1.5*(1-y**2)

    ! add perturbations to trigger turbulence
    ! base flow
    uvw(1) = ux
    uvw(2) = 0
    uvw(3) = 0

    ! first, large scale perturbation, poloidal (vertical churn) and toroidal (horizontal stir)
    kx = 3
    kz = 5
    alpha = kx * 2*PI/llx
    beta = kz * 2*PI/llz
    eps = 0.1
    uvw(1) = uvw(1) - eps*alpha*(5*y**4-6*y**2+1)/(alpha**2+beta**2)*sin(alpha*x+beta*z)
    uvw(2) = uvw(2) + eps*(y**5-2*y**3+y)*cos(alpha*x+beta*z) 
    uvw(3) = uvw(3) - eps*beta*(5*y**4-6*y**2+1)/(alpha**2+beta**2)*sin(alpha*x+beta*z)
    eps = 0.05
    uvw(1) = uvw(1) - eps*beta*(y**2-1)**2 * sin(alpha*x+beta*z+2)
    uvw(3) = uvw(3) + eps*alpha*(y**2-1)**2 *sin(alpha*x+beta*z+2)

    kx = 4
    kz = -3
    alpha = kx * 2*PI/llx
    beta = kz * 2*PI/llz
    eps = 0.1
    uvw(1) = uvw(1) - eps*alpha*(y**2-1)*(5*y**2+4*y-1)/(alpha**2+beta**2)*sin(alpha*x+beta*z+3)
    uvw(2) = uvw(2) + eps*(1+y)*(y**2-1)**2*cos(alpha*x+beta*z+3) 
    uvw(3) = uvw(3) - eps*beta* (y**2-1)*(5*y**2+4*y-1)/(alpha**2+beta**2)*sin(alpha*x+beta*z+3)
    eps = 0.05
    uvw(1) = uvw(1) - eps*beta*(y**2-1)**2 * sin(alpha*x+beta*z+2)
    uvw(3) = uvw(3) + eps*alpha*(y**2-1)**2 *sin(alpha*x+beta*z+2)

    ! second, small scale perturbation
    kx = 17
    kz = 13
    alpha = kx * 2*PI/llx
    beta = kz * 2*PI/llz
    eps = 0.05
    uvw(1) = uvw(1) - eps*alpha*(5*y**4-6*y**2+1)/(alpha**2+beta**2)*sin(alpha*x+beta*z+1)
    uvw(2) = uvw(2) + eps*(y**5-2*y**3+y)*cos(alpha*x+beta*z+1) 
    uvw(3) = uvw(3) - eps*beta*(5*y**4-6*y**2+1)/(alpha**2+beta**2)*sin(alpha*x+beta*z+1)

    kx = 11
    kz = -19
    alpha = kx * 2*PI/llx
    beta = kz * 2*PI/llz
    uvw(1) = uvw(1) - eps*alpha*(5*y**4-6*y**2+1)/(alpha**2+beta**2)*sin(alpha*x+beta*z+1)
    uvw(2) = uvw(2) + eps*(y**5-2*y**3+y)*cos(alpha*x+beta*z+1) 
    uvw(3) = uvw(3) - eps*beta*(5*y**4-6*y**2+1)/(alpha**2+beta**2)*sin(alpha*x+beta*z+1)

  end function channel_ic

end module user

