module user 
  use neko 
  implicit none

contains

  ! Register user defined functions (see user_intf.f90)
  subroutine user_setup(user)
    type(user_t), intent(inout) :: user
    user%initial_conditions => initial_conditions
  end subroutine user_setup

  ! User defined initial condition
  subroutine initial_conditions(scheme_name, fields)
    character(len=*), intent(in) :: scheme_name
    type(field_list_t), intent(inout) :: fields
    integer :: i
    real(kind=rp) :: uvw(3), x, y, z
    type (field_t), pointer :: u, v, w

    u => fields%get("u")
    v => fields%get("v")
    w => fields%get("w")

    do i = 1, u%size()
       x = u%dof%x(i,1,1,1)
       y = u%dof%y(i,1,1,1)
       z = u%dof%z(i,1,1,1)
       uvw = pipe_ic(x, y, z)

       u%x(i,1,1,1) = uvw(1)
       v%x(i,1,1,1) = uvw(2)
       w%x(i,1,1,1) = uvw(3)
    end do
  end subroutine initial_conditions

  function pipe_ic(x, y, z) result(uvw)
    real(kind=rp) :: x, y, z, uvw(3)
    real(kind=rp) :: pi
    real(kind=rp) :: llr, llt, llz
    real(kind=rp) :: r, t, ur, ut ,uz
    real(kind=rp) :: eps, kt, kz, alpha, beta, ran

    pi = 4_rp * atan(1.0_rp)
    
    llr = 1.0_rp
    llt = pi * 2 * llr
    llz = 4*pi*llr

    

    ! calculate polar coords
    r = sqrt(x**2 + y**2)
    
    if (r .eq. 0) then
      t = 0.0
    else 
      t = atan2(y, x)
    end if


    uvw(1) = 0
    uvw(2) = 0
    uvw(3) = 0

    ! Parabolic laminar inflow
    ur = 0
    ut = 0
    uz = 2.0*(1-r**2)

    ! calculate velocity in polar coords

    ! add large scale perutbation
    eps = 0.1
    kz = 3
    kt = 5
    alpha = kz * 2*pi/llz
    beta = kt * 2 * pi /llt
    uz = uz - eps*alpha*r*(6*r**5-8*r**3+2*r)/(alpha**2*r**2+beta**2)*sin(alpha*z+beta*t)
    ur = ur + eps*(r**5-2*r**3+r)*cos(alpha*z+beta*t)
    ut = ut - eps*beta*(6*r**5-8*r**3+2*r)/(alpha**2*r**2+beta**2)*sin(alpha*z+beta*t)
    eps = 0.05
    uz = uz - eps*beta*(r**2-1)**2 * sin(alpha*z+beta*t+2)
    ut = ut + eps*alpha*r*(r**2-1)**2 *sin(alpha*z+beta*t+2)

    eps = 0.1
    kz = 4
    kt = -3
    alpha = kz * 2*PI/llz
    beta = kt * 2*PI/llt
    uz = uz - eps*alpha*r*(6*r**5-8*r**3+2*r)/(alpha**2*r**2+beta**2)*sin(alpha*z+beta*t)
    ur = ur + eps*(r**5-2*r**3+r)*cos(alpha*z+beta*t)
    ut = ut - eps*beta*(6*r**5-8*r**3+2*r)/(alpha**2*r**2+beta**2)*sin(alpha*z+beta*t)
    eps = 0.05
    uz = uz - eps*beta*(r**2-1)**2 * sin(alpha*z+beta*t+2)
    ut = ut + eps*alpha*r*(r**2-1)**2 *sin(alpha*z+beta*t+2)

    
    ! eps = 0.1
    ! kz = 4
    ! kt = -3
    ! alpha = kz * 2*PI/llz
    ! beta = kz * 2*PI/llt
    ! uz = uz - eps*alpha*(r**2-1)*(5*r**2+4*r-1)/(alpha**2+beta**2)*sin(alpha*z+beta*t+3)
    ! ur = ur + eps*(1+r)*(r**2-1)**2*cos(alpha*z+beta*t+3) 
    ! ut = ut - eps*beta* (r**2-1)*(5*r**2+4*r-1)/(alpha**2+beta**2)*sin(alpha*z+beta*t+3)

    ! kz = 4
    ! kt = -3
    ! alpha = kz * 2*pi/llz
    ! beta = kt * 2 * pi /llt
    ! uz = uz - eps*alpha*r*(6*r**5-8*r**3+2*r)/(alpha**2*r**2+beta**2)*sin(alpha*z+beta*t)
    ! ur = ur + eps*(r**5-2*r**3+r)*cos(alpha*z+beta*t)*r
    ! ut = ut - eps*beta*(6*r**5-8*r**3+2*r)/(alpha**2*r**2+beta**2)*sin(alpha*z+beta*t)


    ! add small scale perturbation
    eps = 0.05
    kz = 17
    kt = 13
    alpha = kz * 2*pi/llz
    beta = kt*2*pi/llt
    uz = uz - eps*alpha*r*(6*r**5-8*r**3+2*r)/(alpha**2*r**2+beta**2)*sin(alpha*z+beta*t+1)
    ur = ur + eps*(r**5-2*r**3+r)*cos(alpha*z+beta*t+1)
    ut = ut - eps*beta*(6*r**5-8*r**3+2*r)/(alpha**2*r**2+beta**2)*sin(alpha*z+beta*t+1)

    kz = 11
    kt = -19
    alpha = kz * 2*pi/llz
    beta = kt*2*pi/llt
    uz = uz - eps*alpha*r*(6*r**5-8*r**3+2*r)/(alpha**2*r**2+beta**2)*sin(alpha*z+beta*t+1)
    ur = ur + eps*(r**5-2*r**3+r)*cos(alpha*z+beta*t+1)
    ut = ut - eps*beta*(6*r**5-8*r**3+2*r)/(alpha**2*r**2+beta**2)*sin(alpha*z+beta*t+1)  
    
    ! convert polar to cartesian coords
    uvw(1) = ur*cos(t) - ut*sin(t)
    uvw(2) = ur * sin(t) + ut*cos(t)
    uvw(3) = uz

  end function pipe_ic

end module user
