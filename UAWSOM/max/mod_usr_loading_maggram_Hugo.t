module mod_usr
  use mod_uawsom
  use mod_pfss
  implicit none
  double precision :: usr_grav,rhob,Tiso,pb,bQ0,heatunit,Heatscale
  double precision, allocatable, save :: Br0(:,:), B20(:,:), B30(:,:)
  logical, save :: Br0_initialized = .false.                                      
  logical, save :: B20_initialized = .false.                                      
  logical, save :: B30_initialized = .false.                                      
  !double precision, allocatable :: Bsurf_local(:,:,:)
  double precision, allocatable, save :: Bsurf(:,:) 
  integer, save :: ngl, td_bQ_

contains

  subroutine usr_init()
    unit_length=6.955d10 !cm
    unit_numberdensity=1.d9 !cm^-3
    unit_temperature=1.d6 !K

    !write(*,*) "unit_time (s) = ", unit_length/unit_velocity
    usr_special_bc      => specialbound_usr

    usr_set_parameters => initglobaldata_usr
    usr_init_one_grid  => initonegrid_usr
    usr_gravity        => gravity
    usr_aux_output     => specialvar_output
    usr_add_aux_names  => specialvarnames_output
    usr_source         => special_source
    !usr_process_global => update_surface_B
    usr_modify_output => set_output_vars
    call set_coordinate_system('spherical_3D')
    call uawsom_activate()

    td_bQ_ = var_set_extravar("td_bQ", "td_bQ")

  end subroutine usr_init

  subroutine initglobaldata_usr 
    usr_grav=-2.74d4*unit_length/unit_velocity**2
    heatunit=unit_pressure/unit_time          ! 3.697693390805347E-003 erg*cm^-3/s
    bQ0=1.d-4/heatunit ! background heating power density
    Heatscale = 5.d9

    ! base density and temperature
    rhob=0.44d0
    pb=0.66d0
    Tiso=1.d6/unit_temperature

    trunc=.true.
    lmax=5
    call harm_coef('boundary_2141.dat')
    !call harm_coef('hmisyncr2119.dat') !> Using a different boundary .dat file, since the one included in test is nowhere to be found!
    !call harm_coef('map_hmi_lmax20_cr2238.dat')
    !call harm_coef('hmi.Synoptic_Mr_small.2238.fits')
  end subroutine initglobaldata_usr 

  subroutine initonegrid_usr(ixI^L,ixO^L,w,x)
    !initialize one grid within ixI^L
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_is_finite
    integer, intent(in) :: ixI^L, ixO^L
    double precision, intent(in) :: x(ixI^S,1:ndim)
    double precision, intent(inout) :: w(ixI^S,1:nw)
    
    double precision :: rss,bpf(ixI^S,1:ndir),bpfss(ixI^S,1:ndir),xrss(ixI^S,1:ndim), dr_b0
    double precision :: fmass,BB(ixI^S),delta,MAX0wB01(ixO^S),MIN0wB01(ixO^S),SRadius
    integer :: ix1, ix2, ix3
    logical, save:: first=.true.
    logical, save:: B0check=.true.
    double precision, parameter :: pi = 3.141592653589793d0
    SRadius = 1.0d0
    rss=R_s
    if(mype==0 .and. first) then
      print*,'Global Sun PFSS model'
      print*,'rss           = ',rss
      print*,'R_s           = ',R_s
      print*,'R_0           = ',R_0
      print*,'unit_velocity = ',unit_velocity
      print*,'unit_density  = ',unit_density
      print*,'unit_pressure =  ',unit_pressure
      first=.false.
    endif
    
    w(ixO^S,rho_)=rhob*dexp(usr_grav*R_0**2/Tiso*(1.d0/R_0-1.d0/(x(ixO^S,1))))

    !> Need to provide a pressure profile as we solve for internal energy
    !> Test case pfss in amrvac doesnt solve an energy equation so not needed. 
    w(ixO^S,p_)=pb*dexp(usr_grav*R_0**2/Tiso*(1.d0/R_0-1.d0/(x(ixO^S,1))))

    if(B0field) then
      w(ixO^S,mag(1))=0.d0
      w(ixO^S,mag(2))=0.d0
      w(ixO^S,mag(3))=0.d0
    else 
      xrss=x
      xrss(ixI^S,r_)=rss
      call pfss(ixI^L,ixO^L,bpfss,xrss) 
      if(any(x(ixO^S,r_)<rss)) then
        call pfss(ixI^L,ixO^L,bpf,x) 
        w(ixO^S,mag(1):mag(3))=bpf(ixO^S,1:3)
        where(x(ixO^S,r_)>=rss)
          w(ixO^S,mag(1))=bpfss(ixO^S,1)*(rss/x(ixO^S,r_))**2
          w(ixO^S,mag(2))=0.d0
          w(ixO^S,mag(3))=0.d0
        endwhere
      else
        w(ixO^S,mag(1))=bpfss(ixO^S,1)*(rss/x(ixO^S,r_))**2
        w(ixO^S,mag(2))=0.d0
        w(ixO^S,mag(3))=0.d0
      endif
    endif
    w(ixO^S,mag(1):mag(3))=w(ixO^S,mag(1):mag(3))/unit_magneticfield

    !if (.not. Br0_initialized) then
    !  allocate(Br0(ixOmin2:ixOmax2, ixOmin3:ixOmax3)) 
    !  Br0(ixOmin2:ixOmax2, ixOmin3:ixOmax3) = &
    !        w(ixOmin1, ixOmin2:ixOmax2, ixOmin3:ixOmax3, mag(1))
    !  Br0_initialized = .true.
    !end if

    !if (.not. Br0_initialized) then
    !  allocate(Br0(ixOmin2:ixOmax2, ixOmin3:ixOmax3)) 
    !  do ix2=ixOmin2,ixOmax2
    !    do ix3=ixOmin3,ixOmax3
    !      if (x(ixOmin1,ix2,ix3,1)<(xprobmin1+1.1d0*(x(ixOmin1+1,ix2,ix3,1)-x(ixOmin1,ix2,ix3,1)))) then
    !        Br0(ixOmin2:ixOmax2, ixOmin3:ixOmax3) = &
    !              w(ixOmin1, ixOmin2:ixOmax2, ixOmin3:ixOmax3, mag(1))
    !      end if
    !    end do
    !  end do
    !  Br0_initialized = .true.
    !end if
    
    !if (firstprocess) then
      if (.not. Br0_initialized) then
        allocate(Br0(ixOmin2:ixOmax2, ixOmin3:ixOmax3)) 
        do ix2=ixOmin2,ixOmax2
          do ix3=ixOmin3,ixOmax3
            if (x(ixOmin1,ix2,ix3,1)<(xprobmin1+1.1d0*(x(ixOmin1+1,ix2,ix3,1)-x(ixOmin1,ix2,ix3,1)))) then
              Br0(ix2, ix3) = w(ixOmin1, ix2, ix3, mag(1))
            end if
          end do
        end do
        Br0_initialized = .true.
      end if
    !end if

    if (.not. B20_initialized) then
      allocate(B20(ixOmin2:ixOmax2, ixOmin3:ixOmax3)) 
      do ix2=ixOmin2,ixOmax2
        do ix3=ixOmin3,ixOmax3
          if (x(ixOmin1,ix2,ix3,1)<(xprobmin1+1.1d0*(x(ixOmin1+1,ix2,ix3,1)-x(ixOmin1,ix2,ix3,1)))) then
            B20(ix2, ix3) = w(ixOmin1, ix2, ix3, mag(1))
          end if
        end do
      end do
      B20_initialized = .true.
    end if

    if (.not. B30_initialized) then
      allocate(B30(ixOmin2:ixOmax2, ixOmin3:ixOmax3)) 
      do ix2=ixOmin2,ixOmax2
        do ix3=ixOmin3,ixOmax3
          if (x(ixOmin1,ix2,ix3,1)<(xprobmin1+1.1d0*(x(ixOmin1+1,ix2,ix3,1)-x(ixOmin1,ix2,ix3,1)))) then
            B30(ix2, ix3) = w(ixOmin1, ix2, ix3, mag(1))
          end if
        end do
      end do
      B30_initialized = .true.
    end if
    
    w(ixO^S,mom(1))    = 1.0d0*w(ixO^S,rho_)*(log(1.d0 + (x(ixO^S,1)-SRadius)/(5*SRadius)))**0.5d0 !> Parker inspired initial wind
    !w(ixO^S,mom(2:3)) = 0.d0

    MAX0wB01(ixO^S) = max(0.0d0,w(ixO^S,mag(1)))
    MIN0wB01(ixO^S) = min(0.0d0,w(ixO^S,mag(1)))

    !w(ixO^S,wkminus_) = 1.0d-2*dexp(-(x(ixO^S,1)-(xprobmin1))/1.0d0) 
    !w(ixO^S,wkplus_)  = 1.0d-2*dexp(-(x(ixO^S,1)-(xprobmin1))/1.0d0) 

    !w(ixO^S,wkminus_) = 0.d-6 + 1.67d-2*(0.0d0+1.0d0*MAX0wB01(ixO^S))*dexp(-(x(ixO^S,1)-(xprobmin1))/1.0d0)
    !w(ixO^S,wkplus_)  = 0.d-6 - 1.67d-2*(-0.0d0+1.0d0*MIN0wB01(ixO^S))*dexp(-(x(ixO^S,1)-(xprobmin1))/1.0d0)
  
    w(ixO^S,wkminus_) = 1.67d-1*dsqrt(w(ixO^S,rho_)/rhob)*merge(1.d0, 0.d0, MAX0wB01(ixO^S) > 0.d0)
    w(ixO^S,wkplus_) = 1.67d-1*dsqrt(w(ixO^S,rho_)/rhob)*merge(1.d0, 0.d0, MIN0wB01(ixO^S) < 0.d0)

  end subroutine initonegrid_usr

  !subroutine surface_B_grid(ixI^L, ixO^L, qt, wCT, x, Bsurf_local)
  !  integer, intent(in) :: ixI^L, ixO^L 
  !  double precision, intent(in) :: qt 
  !  double precision, intent(in) :: wCT(ixI^S,1:nw) 
  !  double precision, intent(in) :: x(ixI^S,1:ndim) 
  !  double precision, intent(inout) :: Bsurf_local(ixOmin2:ixOmax2,ixOmin3:ixOmax3,1:3) 
  !  integer :: ix1, ix2, ix3 
  !  integer :: radial_surface_index 
  !  double precision, parameter :: eps = 0.0312d0 
  !  double precision :: r_surface 
  !  ! Set the surface radius (your bottom boundary) 
  !  r_surface = 1.0d0 
  !  !Bsurf_local(ixOmin2:ixOmax2, ixOmin3:ixOmax3, 1:3) = 0.0d0 
  !  ! Only process if this block actually contains the surface 
  !  if (all((x(ixOmin1, ixOmin2:ixOmax2, ixOmin3:ixOmax3,1) - r_surface) <= eps)) then 
  !    Bsurf_local(ixOmin2:ixOmax2, ixOmin3:ixOmax3, 1:3) = wCT(ixOmin1, ixOmin2:ixOmax2, ixOmin3:ixOmax3, mag(1:3)) 
  !  end if 
  !end subroutine surface_B_grid

  !call surface_B_grid(ixG^LL, ixM^LL, qt, block%w, block%x, Bsurf_local)

  !subroutine update_surface_B(iit, qt)
  !  use mod_global_parameters
  !  integer, intent(in)          :: iit
  !  double precision, intent(in) :: qt
  !  integer :: iigrid, igrid
  !  integer :: ntheta, nphi
  !  ! Allocate once
  !  if (.not. allocated(Bsurf_local)) then
  !    allocate(Bsurf_local(ixGlo2:ixGhi2, ixGlo3:ixGhi3, 1:3))
  !    allocate(Bsurf(ixGlo2:ixGhi2, ixGlo3:ixGhi3, 1:3))
  !  end if
  !  Bsurf_local = 0.d0
  !  ! Loop over blocks
  !  do iigrid = 1, igridstail
  !    igrid = igrids(iigrid)
  !    block => ps(igrid)
  !    call surface_B_grid(ixG^LL, ixM^LL, qt, block%w, block%x)
  !  end do
  !  ! Global size
  !  ntheta = size(Bsurf_local,1)
  !  nphi   = size(Bsurf_local,2)
  !  ! Combine across MPI ranks
  !  call MPI_ALLREDUCE(Bsurf_local, Bsurf, ntheta*nphi*3, &
  !      MPI_DOUBLE_PRECISION, MPI_SUM, icomm, ierrmpi)
  !end subroutine update_surface_B

  !subroutine update_surface_B(iit, qt)
  !  integer, intent(in) :: iit
  !  double precision, intent(in) :: qt
  !  integer :: iigrid, igrid
  !  integer :: ix1, ix2, ix3
  !  integer :: Bsurf_nx2, Bsurf_nx3
  !  integer :: inx2, inx3
  !  double precision :: nx2, nx3, dnx2, dnx3
  !  double precision, allocatable :: Bsurf_int(:,:)
  !  Bsurf_nx2 = domain_nx2 !> include in future (AMR): * 2**(refine_max_level - 1)
  !  Bsurf_nx3 = domain_nx3 !> include in future (AMR): * 2**(refine_max_level - 1)
  !  allocate(Bsurf_int(Bsurf_nx2, Bsurf_nx3))
  !  Bsurf_int = 0.d0
  !  dnx2 = (xprobmax2 - xprobmin2) / dble(Bsurf_nx2)
  !  dnx3 = (xprobmax3 - xprobmin3) / dble(Bsurf_nx3)
  !  do iigrid = 1, igridstail
  !    igrid = igrids(iigrid)
  !    block => ps(igrid)
  !    if (block%x(ixMlo1,ixMlo2,ixMlo3,1) <= xprobmin1 + 0.6d0*dxlevel(1)) then
  !      do ix2 = ixMlo2, ixMhi2
  !        do ix3 = ixMlo3, ixMhi3
  !          nx2 = block%x(ixMlo1, ix2, ix3, 2)
  !          nx3 = block%x(ixMlo1, ix2, ix3, 3)
  !          inx2 = ceiling((nx2 - xprobmin2) / dnx2)
  !          inx3 = ceiling((nx3 - xprobmin3) / dnx3)
  !          Bsurf_int(inx2, inx3) = block%w(ixMlo1, ix2, ix3, mag(1))
  !        end do
  !      end do
  !    end if
  !  end do
  !  call MPI_Allreduce(Bsurf_int, Bsurf, size(Bsurf_int), MPI_DOUBLE_PRECISION, &
  !                    MPI_SUM, MPI_COMM_WORLD, ierrmpi)
  !  deallocate(Bsurf_int)
  !end subroutine update_surface_B

  subroutine special_source(qdt,ixI^L,ixO^L,iw^LIM,qtC,wCT,qt,w,x)
    use mod_global_parameters
    integer, intent(in) :: ixI^L, ixO^L, iw^LIM
    double precision, intent(in) :: qdt, qtC, qt
    double precision, intent(in) :: x(ixI^S,1:ndim), wCT(ixI^S,1:nw)
    double precision, intent(inout) :: w(ixI^S,1:nw)
    double precision :: bQgrid(ixI^S), td_bQgrid(ixI^S), gamma_1
    double precision, allocatable :: Bsurf_local(:,:,:)
    integer :: ix^D

    ! add global background heating bQ
    !call getbQ(bQgrid,ixI^L,ixO^L,qtC,wCT,x)
    !w(ixO^S,e_)=w(ixO^S,e_)+qdt*bQgrid(ixO^S)
    
    gamma_1=uawsom_gamma-1.d0
    do ix1=ixOmin1,ixOmax1
      do ix2=ixOmin2,ixOmax2
        do ix3=ixOmin3,ixOmax3
          w(ix1,ix2,ix3,e_)=max(w(ix1,ix2,ix3,e_),w(ix1,ix2,ix3,rho_)*0.3d0/gamma_1)
        end do
      end do
    end do

  end subroutine special_source

  subroutine getbQ(bQgrid,ixI^L,ixO^L,qt,w,x)
    use mod_random
  ! calculate background heating bQ
    integer, intent(in) :: ixI^L, ixO^L
    double precision, intent(in) :: qt, x(ixI^S,1:ndim), w(ixI^S,1:nw)
    double precision :: bQgrid(ixI^S), pth(ixI^S), Tmp(ixO^S), tau(ixO^S)
    double precision, save :: qt0 = 0.0, fqt = 0.0, rr(50)
    integer :: i
    bQgrid(ixO^S) = 0.0d0*bQ0*dexp(-(x(ixO^S,1)-xprobmin1)/(Heatscale/unit_length)) !*(0.5d0*(1.d0 - tanh((qt - 5.d0))))

    !call uawsom_get_pthermal(w,x,ixI^L,ixI^L,pth)
    !Tmp(ixO^S) = pth(ixO^S)/w(ixO^S,rho_)
    !where(Tmp(ixO^S) < 1.d4/unit_temperature)
    !  tau(ixO^S) = exp(-(x(ixO^S,1)-1.d0)/Hr)
    !  bQgrid(ixO^S) = 5.d-2*(1.d0 - exp(-tau(ixO^S)/0.1d0))*4.d0*tau(ixO^S)/Hr*stefboltz*(0.75d0*0.0058d0**4*(tau(ixO^S) +&
    !                  0.71d0-0.133d0/(1.d0 + 0.15d0*tau(ixO^S)**0.73d0)**17.4d0) - Tmp(ixO^S)**4.d0)
    !endwhere
  end subroutine getbQ


  !subroutine get_time_dep_bQ(td_bQgrid,ixI^L,ixO^L,w,x)
  !  use mod_random
  ! calculate background heating bQ when internal energy drops below user defined value
  ! this value is governed by a user defined temperature and uses the ideal gas law
  !  integer, intent(in) :: ixI^L, ixO^L
  !  double precision, intent(in) :: w(ixI^S,1:nw), x(ixI^S,1:ndim)
  !  double precision :: usr_Tmin, td_bQgrid(ixI^S), gamma_1
  !  integer :: ix^D
  !  td_bQgrid(ixI^S) = 0.0d0
  !  gamma_1=uawsom_gamma-1.d0
  !  usr_Tmin = 0.3d0 !> 0.3 MK
  !  do ix1=ixOmin1,ixOmax1  
  !    do ix2=ixOmin2,ixOmax2
  !      do ix3=ixOmin3,ixOmax3  
  !        if (w(ix1,ix2,ix3,e_) < w(ix1,ix2,ix3,rho_)*usr_Tmin/gamma_1) then
  !          td_bQgrid(ix1,ix2,ix3) = w(ix1,ix2,ix3,rho_)*usr_Tmin/gamma_1 - w(ix1,ix2,ix3,e_)
  !        end if
  !      end do
  !    end do
  !  end do     
  !end subroutine get_time_dep_bQ

  subroutine gravity(ixI^L,ixO^L,wCT,x,gravity_field)
    integer, intent(in)             :: ixI^L, ixO^L
    double precision, intent(in)    :: x(ixI^S,1:ndim)
    double precision, intent(in)    :: wCT(ixI^S,1:nw)
    double precision, intent(out)   :: gravity_field(ixI^S,ndim)
    double precision                :: ggrid(ixI^S)

    gravity_field=0.d0
    call getggrav(ggrid,ixI^L,ixO^L,x)
    gravity_field(ixO^S,1)=ggrid(ixO^S)

  end subroutine gravity

  subroutine getggrav(ggrid,ixI^L,ixO^L,x)
    integer, intent(in) :: ixI^L,ixO^L
    double precision, intent(in) :: x(ixI^S,1:ndim)
    double precision, intent(out) :: ggrid(ixI^S)

    integer :: ix1

    do ix1=ixOmin1,ixOmax1
      ggrid(ix1,ixOmin2:ixOmax2,ixOmin3:ixOmax3)=usr_grav*(R_0/&
          x(ix1,ixOmin2,ixOmin3,1))**2
    enddo

  end subroutine getggrav

  subroutine specialvar_output(ixI^L,ixO^L,w,x,normconv)
    integer, intent(in)                :: ixI^L,ixO^L
    double precision, intent(in)       :: x(ixI^S,1:ndim)
    double precision                   :: w(ixI^S,nw+nwauxio)
    double precision                   :: normconv(0:nw+nwauxio)
    double precision                   :: csound2(ixI^S)

    w(ixO^S,nw+1)=w(ixO^S,mag(1))
    w(ixO^S,nw+2)=w(ixO^S,mag(2))
    w(ixO^S,nw+3)=w(ixO^S,mag(3))

  end subroutine specialvar_output

  subroutine specialvarnames_output(varnames)
    character(len=*) varnames

    varnames='br bth bph'

  end subroutine specialvarnames_output

  subroutine specialbound_usr(qt,ixI^L,ixO^L,iB,w,x)
    ! special boundary types, user defined
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_is_finite
    integer, intent(in) :: ixO^L, iB, ixI^L
    double precision, intent(in) :: qt, x(ixI^S,1:ndim)
    double precision, intent(inout) :: w(ixI^S,1:nw)
    double precision :: rss,bpf(ixI^S,1:ndir),bpfss(ixI^S,1:ndir),xrss(ixI^S,1:ndim)
    double precision :: tmp(ixI^S), SRadius, h1_0(ixI^S,1:ndir), h1_1(ixI^S,1:ndir), h1_2(ixI^S,1:ndir)
    double precision :: pth(ixI^S),Pin(ixI^S), h1(ixI^S,1:ndir), gamma_1, inv_gamma_1, MAX0wB01(ixO^S), MIN0wB01(ixO^S)
    integer :: ix^D,ixOs^L,ixC^L,hxC^L,jxO^L,idir,ixIM^L,ir,ith,iph
    
    gamma_1=uawsom_gamma-1.d0
    inv_gamma_1=1.d0/gamma_1
    SRadius = 1.d0

    !	iB	integer indicating direction of boundary
    select case(iB)
    case(1)
      ixIMmin1=ixOmax1+1;ixIMmax1=ixOmax1+4;
        
      w(ixOmin1^%1ixO^S,mag(2))=w(ixOmax1+1^%1ixO^S,mag(2))
      w(ixOmax1^%1ixO^S,mag(2))=w(ixOmax1+1^%1ixO^S,mag(2))

      w(ixOmin1^%1ixO^S,mag(3))=w(ixOmax1+1^%1ixO^S,mag(3))
      w(ixOmax1^%1ixO^S,mag(3))=w(ixOmax1+1^%1ixO^S,mag(3))
     
      !w(ixOmin1^%1ixO^S,mag(2))=B20(:,:)
      !w(ixOmax1^%1ixO^S,mag(2))=B20(:,:)
      !write(*,*)"B20 = ", maxval(abs(B20(:,:)))

      !w(ixOmin1^%1ixO^S,mag(3))=B30(:,:)
      !w(ixOmax1^%1ixO^S,mag(3))=B30(:,:)
      !write(*,*)"B20 = ", maxval(abs(B30(:,:)))

      w(ixOmin1^%1ixO^S,mag(1)) = Br0(:,:)
      w(ixOmax1^%1ixO^S,mag(1)) = Br0(:,:)

      do ix1=ixOmin1,ixOmax1
        do ix2=ixOmin2,ixOmax2 
          do ix3=ixOmin3,ixOmax3
            MAX0wB01(ix1,ix2,ix3) = max(0.0d0,w(ixOmin1,ix2,ix3,mag(1)))
            MIN0wB01(ix1,ix2,ix3) = min(0.0d0,w(ixOmin1,ix2,ix3,mag(1)))
          end do
        end do
      end do

      do ix2 = ixOmin2,ixOmax2
        do ix3 = ixOmin3,ixOmax3
          !w(ixOmin1,ix2,ix3,wkminus_) = 0.0d-6 + 1.67d-2*(0.0d0+1.0d0*MAX0wB01(ixOmax1,ix2,ix3))
          !w(ixOmax1,ix2,ix3,wkminus_) = 0.0d-6 + 1.67d-2*(0.0d0+1.0d0*MAX0wB01(ixOmax1,ix2,ix3))
          !w(ixOmin1,ix2,ix3,wkplus_)  = 0.0d-6 - 1.67d-2*(1.0d0*MIN0wB01(ixOmax1,ix2,ix3)-0.0d0)
          !w(ixOmax1,ix2,ix3,wkplus_)  = 0.0d-6 - 1.67d-2*(1.0d0*MIN0wB01(ixOmax1,ix2,ix3)-0.0d0)

          w(ixOmin1,ix2,ix3,wkminus_) = 1.67d-1*dsqrt(w(ixOmax1+1,ix2,ix3,rho_)/rhob)*merge(1.d0, 0.d0, MAX0wB01(ixOmax1,ix2,ix3) > 0.d0)
          w(ixOmax1,ix2,ix3,wkminus_) = 1.67d-1*dsqrt(w(ixOmax1+1,ix2,ix3,rho_)/rhob)*merge(1.d0, 0.d0, MAX0wB01(ixOmax1,ix2,ix3) > 0.d0)
          w(ixOmin1,ix2,ix3,wkplus_) = 1.67d-1*dsqrt(w(ixOmax1+1,ix2,ix3,rho_)/rhob)*merge(1.d0, 0.d0, MIN0wB01(ixOmax1,ix2,ix3) < 0.d0)
          w(ixOmax1,ix2,ix3,wkplus_) = 1.67d-1*dsqrt(w(ixOmax1+1,ix2,ix3,rho_)/rhob)*merge(1.d0, 0.d0, MIN0wB01(ixOmax1,ix2,ix3) < 0.d0)
        end do
      end do

      !do ix2=ixOmin2,ixOmax2
      !  do ix3=ixOmin3,ixOmax3
      !    if (MAX0wB01(ixOmin1,ix2,ix3)>0.0d0)then 
      !      w(ixOmin1,ix2,ix3,wkplus_) = w(ixOmax1+1,ix2,ix3,wkplus_)
      !      w(ixOmax1,ix2,ix3,wkplus_) = w(ixOmax1+1,ix2,ix3,wkplus_)
      !      w(ixOmin1,ix2,ix3,wkminus_) = 1.d-2
      !      w(ixOmax1,ix2,ix3,wkminus_) = 1.d-2
      !    else 
      !      w(ixOmin1,ix2,ix3,wkminus_) = w(ixOmax1+1,ix2,ix3,wkminus_)
      !      w(ixOmax1,ix2,ix3,wkminus_) = w(ixOmax1+1,ix2,ix3,wkminus_)
      !      w(ixOmin1,ix2,ix3,wkplus_) = 1.d-2
      !     w(ixOmax1,ix2,ix3,wkplus_) = 1.d-2
      !    end if
      !  end do
      !end do

      w(ixOmax1^%1ixO^S,mom(1):mom(3)) = w(ixOmax1+1^%1ixO^S,mom(1):mom(3)) 
      w(ixOmin1^%1ixO^S,mom(1):mom(3)) = w(ixOmax1+1^%1ixO^S,mom(1):mom(3))

      w(ixOmin1^%1ixO^S,wAminus_) = w(ixOmax1+1^%1ixO^S,wAminus_) 
      w(ixOmax1^%1ixO^S,wAminus_) = w(ixOmax1+1^%1ixO^S,wAminus_)

      w(ixOmin1^%1ixO^S,wAplus_) = w(ixOmax1+1^%1ixO^S,wAplus_)
      w(ixOmax1^%1ixO^S,wAplus_) = w(ixOmax1+1^%1ixO^S,wAplus_)

      !w(ixOmin1^%1ixO^S,wkminus_) = w(ixOmax1+1^%1ixO^S,wkminus_) 
      !w(ixOmax1^%1ixO^S,wkminus_) = w(ixOmax1+1^%1ixO^S,wkminus_)

      !w(ixOmin1^%1ixO^S,wkplus_) = w(ixOmax1+1^%1ixO^S,wkplus_)
      !w(ixOmax1^%1ixO^S,wkplus_) = w(ixOmax1+1^%1ixO^S,wkplus_)
       
      h1(ixOmax1^%1ixO^S,1) = x(ixOmax1+1^%1ixO^S,1) - x(ixOmax1^%1ixO^S,1) ! grid spacing
      Pin(ixOmax1^%1ixO^S) = (w(2+ixOmax1^%1ixO^S,e_)/inv_gamma_1) - 2*h1(ixOmax1^%1ixO^S,1)*usr_grav*(SRadius/x(ixOmax1+1^%1ixO^S,1))**2*w(ixOmax1+1^%1ixO^S,rho_)
      w(ixOmax1^%1ixO^S,rho_) = w(ixOmax1+2^%1ixO^S,rho_) - 2*h1(ixOmax1^%1ixO^S,1)*usr_grav*(SRadius/x(ixOmax1+1^%1ixO^S,1))**2*w(ixOmax1+1^%1ixO^S,rho_)**2.d0/(w(ixOmax1+1^%1ixO^S,e_)/inv_gamma_1) 
      
      ! Energy in the ghost cell ignores contribution from wave energy 
      w(ixOmax1^%1ixO^S,e_) = Pin(ixOmax1^%1ixO^S)*inv_gamma_1

      ! Arbitrary when the grid spacing is equal
      h1(ixOmin1^%1ixO^S,1) = x(ixOmax1^%1ixO^S,1) - x(ixOmin1^%1ixO^S,1)
      Pin(ixOmin1^%1ixO^S) = (w(ixOmax1+1^%1ixO^S,e_)/inv_gamma_1) - 2*h1(ixOmin1^%1ixO^S,1)*usr_grav*(SRadius/x(ixOmax1^%1ixO^S,1))**2*w(ixOmax1^%1ixO^S,rho_)
      w(ixOmin1^%1ixO^S,rho_) = w(ixOmax1+1^%1ixO^S,rho_) - 2*h1(ixOmin1^%1ixO^S,1)*usr_grav*(SRadius/x(ixOmax1^%1ixO^S,1))**2*w(ixOmax1^%1ixO^S,rho_)**2.d0/Pin(ixOmax1^%1ixO^S)
      
      ! Energy in ghost cell
      w(ixOmin1^%1ixO^S,e_) = Pin(ixOmin1^%1ixO^S)*inv_gamma_1 

      !> For uni-stretched grid
      !h1_0(ixOmax1^%1ixO^S,1) = x(ixOmax1^%1ixO^S,1) - x(ixOmin1^%1ixO^S,1)
      !h1_1(ixOmax1^%1ixO^S,1) = x(ixOmax1+1^%1ixO^S,1) - x(ixOmax1^%1ixO^S,1)
      !h1_2(ixOmax1^%1ixO^S,1) = x(ixOmax1+2^%1ixO^S,1) - x(ixOmax1+1^%1ixO^S,1)

      !> P_0 = P_2 - rho_1*grav_1*grid_spacing
      !Pin(ixOmax1^%1ixO^S) = (w(ixOmax1+2^%1ixO^S,e_)*gamma_1) - ((w(ixOmax1+1^%1ixO^S,rho_)*usr_grav*(SRadius/x(ixOmax1+1^%1ixO^S,1))**2)&
      !                        *h1_1(ixOmax1^%1ixO^S,1)*h1_2(ixOmax1^%1ixO^S,1)*(h1_1(ixOmax1^%1ixO^S,1)+h1_2(ixOmax1^%1ixO^S,1)) + &
      !                        (h1_1(ixOmax1^%1ixO^S,1)**2.0d0 - h1_2(ixOmax1^%1ixO^S,1)**2.0d0)*w(ixOmax1+1^%1ixO^S,e_)*gamma_1 - &
      !                        h1_1(ixOmax1^%1ixO^S,1)**2.0d0*w(ixOmax1+2^%1ixO^S,e_)*gamma_1)/h1_2(ixOmax1^%1ixO^S,1)**2.d0
      
      !> rho_0 = rho_1*P_0/P_1 <==> P_1/rho_1 = P_0/rho_0 ==> Isothermal                  
      !w(ixOmax1^%1ixO^S,rho_) = w(ixOmax1+1^%1ixO^S,rho_)*Pin(ixOmax1^%1ixO^S)/(w(ixOmax1+1^%1ixO^S,e_)*gamma_1)
      !w(ixOmax1^%1ixO^S,e_) = Pin(ixOmax1^%1ixO^S)*inv_gamma_1

      !Pin(ixOmin1^%1ixO^S) = (w(ixOmax1+1^%1ixO^S,e_)*gamma_1) - ((w(ixOmax1^%1ixO^S,rho_)*usr_grav*(SRadius/x(ixOmax1^%1ixO^S,1))**2)&
      !                        *h1_0(ixOmax1^%1ixO^S,1)*h1_1(ixOmax1^%1ixO^S,1)*(h1_0(ixOmax1^%1ixO^S,1)+h1_1(ixOmax1^%1ixO^S,1)) + &
      !                        (h1_0(ixOmax1^%1ixO^S,1)**2.0d0 - h1_1(ixOmax1^%1ixO^S,1)**2.0d0)*w(ixOmax1^%1ixO^S,e_)*gamma_1 - &
      !                        h1_0(ixOmax1^%1ixO^S,1)**2.0d0*w(ixOmax1+1^%1ixO^S,e_)*gamma_1)/h1_1(ixOmax1^%1ixO^S,1)**2.d0
      !w(ixOmin1^%1ixO^S,rho_) = w(ixOmax1^%1ixO^S,rho_)*Pin(ixOmin1^%1ixO^S)/(w(ixOmax1^%1ixO^S,e_)*gamma_1)
      !w(ixOmin1^%1ixO^S,e_) = Pin(ixOmin1^%1ixO^S)*inv_gamma_1


    case(2)
      ixIMmin1=ixOmin1-2;ixIMmax1=ixOmin1-1;

      w(ixOmin1^%1ixO^S,mag(1)) = w(ixOmin1-1^%1ixO^S,mag(1)) !> Zero gradient
      w(ixOmax1^%1ixO^S,mag(1)) = w(ixOmin1-1^%1ixO^S,mag(1)) 

      w(ixOmin1^%1ixO^S,mom(1):mom(3)) = w(ixOmin1-1^%1ixO^S,mom(1):mom(3))
      w(ixOmax1^%1ixO^S,mom(1):mom(3)) = w(ixOmin1-1^%1ixO^S,mom(1):mom(3))

      w(ixOmin1^%1ixO^S,wkminus_) = w(ixOmin1-1^%1ixO^S,wkminus_)
      w(ixOmax1^%1ixO^S,wkminus_) = w(ixOmin1-1^%1ixO^S,wkminus_)

      w(ixOmin1^%1ixO^S,wkplus_) = w(ixOmin1-1^%1ixO^S,wkplus_)
      w(ixOmax1^%1ixO^S,wkplus_) = w(ixOmin1-1^%1ixO^S,wkplus_)

      w(ixOmin1^%1ixO^S,wAminus_) = w(ixOmin1-1^%1ixO^S,wAminus_)
      w(ixOmax1^%1ixO^S,wAminus_) = w(ixOmin1-1^%1ixO^S,wAminus_)

      w(ixOmin1^%1ixO^S,wAplus_) = w(ixOmin1-1^%1ixO^S,wAplus_)
      w(ixOmax1^%1ixO^S,wAplus_) = w(ixOmin1-1^%1ixO^S,wAplus_)
      h1(ixOmin1^%1ixO^S,1) = x(ixOmax1^%1ixO^S,1) - x(ixOmin1^%1ixO^S,1) ! grid spacing
      
      Pin(ixOmin1^%1ixO^S) = (w(ixOmin1-2^%1ixO^S,e_)/inv_gamma_1) + 2*h1(ixOmin1^%1ixO^S,1)*usr_grav*w(ixOmin1-1^%1ixO^S,rho_)*(SRadius/x(ixOmin1-1^%1ixO^S,1))**2
      w(ixOmin1^%1ixO^S,rho_) = w(ixOmin1-2^%1ixO^S,rho_) + 2*h1(ixOmin1^%1ixO^S,1)*usr_grav*(SRadius/x(ixOmin1-1^%1ixO^S,1))**2*w(ixOmin1-1^%1ixO^S,rho_)**2.d0/(w(ixOmin1-1^%1ixO^S,e_)/inv_gamma_1)
      w(ixOmin1^%1ixO^S,e_) = Pin(ixOmin1^%1ixO^S)*inv_gamma_1
      w(ixOmin1^%1ixO^S,p_) = Pin(ixOmin1^%1ixO^S)

      h1(ixOmax1^%1ixO^S,1) = x(ixOmax1+1^%1ixO^S,1) - x(ixOmax1^%1ixO^S,1)

      Pin(ixOmax1^%1ixO^S) = (w(ixOmin1-1^%1ixO^S,e_)/inv_gamma_1) + 2*h1(ixOmax1^%1ixO^S,1)*usr_grav*(SRadius/x(ixOmin1^%1ixO^S,1))**2*w(ixOmin1^%1ixO^S,rho_)
      w(ixOmax1^%1ixO^S,rho_) = w(ixOmin1-1^%1ixO^S,rho_) + 2*h1(ixOmax1^%1ixO^S,1)*usr_grav*(SRadius/x(ixOmin1^%1ixO^S,1))**2*w(ixOmin1^%1ixO^S,rho_)**2.d0/Pin(ixOmin1^%1ixO^S)
      w(ixOmax1^%1ixO^S,e_) = Pin(ixOmax1^%1ixO^S)*inv_gamma_1
      w(ixOmax1^%1ixO^S,p_) = Pin(ixOmax1^%1ixO^S)

    case default
       call mpistop("Special boundary is not defined for this region")

    end select   

  end subroutine specialbound_usr

  subroutine set_output_vars(ixI^L,ixO^L,qt,w,x)
    use mod_global_parameters
    integer, intent(in)             :: ixI^L,ixO^L
    double precision, intent(in)    :: qt,x(ixI^S,1:ndim)
    double precision, intent(inout) :: w(ixI^S,1:nw)
    double precision :: gamma_1
    integer          :: idir,idirmin
    
    gamma_1=uawsom_gamma-1.d0

    w(ixO^S,td_bQ_)=max(0.0d0,w(ixO^S,rho_)*0.3d0/gamma_1 - w(ixO^S,e_))

  end subroutine set_output_vars

end module mod_usr
