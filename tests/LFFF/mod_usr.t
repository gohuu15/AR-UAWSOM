!> Extrapolated Magnetic field from magnetogram
module mod_usr
  use mod_uawsom
  !use mod_lfff
  implicit none
  integer, parameter :: jmax=8000
  double precision, allocatable :: pbc(:),rbc(:)
  ! 1D solar atmosphere table for pressure, density, and height
  double precision :: pa(jmax),ra(jmax),ya(jmax)
  double precision :: usr_grav,SRadius,rhob,Tiso,dr,gzone,bQ0


  !MAGNETOGRAM PARAMETERS
  integer, save :: nx1,nx2
  double precision, save :: Bzmax,darea
  double precision, allocatable, save :: Bz0(:,:)
  double precision, allocatable, save :: xa1(:),xa2(:)


  integer :: Temp_, b1t_, b2t_, b3t_, j3_
  integer :: Alfv_, vsound_, divB_, beta_
  integer :: bQ_, rad_, thcond_,Bmg_,Qk_

  !!HMI
  double precision :: lalpha,llift
  logical, save :: firstusrglobaldata=.true.

contains

  !==============================================================================
  ! Purpose: to include global parameters, set user methods, set coordinate
  !          system and activate physics module.
  !==============================================================================
  subroutine usr_init()

    unit_length        = 1.d9 ! cm
    unit_temperature   = 1.d6 ! K
    unit_numberdensity = 1.d9 ! cm^-3

    usr_set_parameters  => initglobaldata_usr
    usr_init_one_grid   => initonegrid_usr
    usr_special_bc      => specialbound_usr
    usr_source          => specialsource
    usr_gravity         => gravity
    usr_refine_grid     => special_refine_grid
    usr_set_B0          => specialset_B0
    usr_aux_output      => specialvar_output
    usr_add_aux_names   => specialvarnames_output

    usr_modify_output   => set_output_vars


    call set_coordinate_system("Cartesian_3D")
    call uawsom_activate()


    Temp_ = var_set_extravar("Te", "Te")
    b1t_ = var_set_extravar("b1t", "b1t")
    b2t_ = var_set_extravar("b2t", "b2t")
    b3t_ = var_set_extravar("b3t", "b3t")
    j3_ = var_set_extravar("j3", "j3")

    Alfv_ = var_set_extravar("Alfv", "Alfv")
    vsound_ = var_set_extravar("vsound", "vsound")
    divB_ = var_set_extravar("divB", "divB")
    beta_ = var_set_extravar("beta", "beta")

    bQ_ = var_set_extravar("bQ", "bQ")
    rad_ = var_set_extravar("rad", "rad")
    thcond_ = var_set_extravar("thcond", "thcond")
    Bmg_ = var_set_extravar("Bmag", "Bmag")
    Qk_ = var_set_extravar("Qk", "Qk")
  end subroutine usr_init

  !==============================================================================
  ! Purpose: to initialize user public parameters and reset global parameters.
  !          Input data are also read here.
  !==============================================================================
  subroutine initglobaldata_usr()
    double precision :: x0, y0, z0, r0, h, theta, L, Bperp,dz
    integer :: ixp, nphalf,i_nx

    !unit_density       = 1.4d0*mass_H*unit_numberdensity               ! 2.341668000000000E-015 g*cm^-3
    !unit_pressure      = 2.3d0*unit_numberdensity*k_B*unit_temperature ! 0.317538000000000 erg*cm^-3
    !unit_magneticfield = dsqrt(miu0*unit_pressure)                     ! 1.99757357615242 Gauss
    !unit_velocity      = unit_magneticfield/dsqrt(miu0*unit_density)   ! 1.16448846777562E007 cm/s = 116.45 km/s
    !unit_time          = unit_length/unit_velocity                     ! 85.8746159942810 s

    if(.not.uawsom_energy) then
      ! bottom density
      rhob=2.d0
      ! isothermal uniform temperature
      Tiso= uawsom_adiab
    end if

    !!TODO : hardcoding cell size ???
    gzone=0.2d0
    ! cell size in 1D solar atmosphere table
    dr=(2.d0*gzone+xprobmax3-xprobmin3)/dble(jmax)
    usr_grav=-2.74d4*unit_length/unit_velocity**2  ! solar gravity
    SRadius=6.955d10/unit_length                   ! Solar radius

    !!HMI
    lalpha=0.1d0    ! alpha coefficient for linear force-free field
    dz = (xprobmax3-xprobmin3)/domain_nx3
    llift=dz*1.0d0*0.5d0     ! lift up domain above bottom magnetogram
                   ! Usually, we need to lift up domain above bottom magnetogram by 0.5*dz, since the potential
                   ! field assumes the bottom boundary lies on the cell surface between the
                   ! ghost layers and the physcial domain, while we want the bottom boundary
                   ! lies on the cell center of the inner ghost layer.

    if(uawsom_energy) call inithdstatic

    !!HMI : prepare magnetogram at the bottom
    if(firstusrglobaldata) then
      call init_b_fff_data('dat/B_magnetogram.dat',unit_length,unit_magneticfield)
      if (mype ==0) then
        print*,'llift =', llift
        print*, 'nx1 :', nx1
        print*, 'nx2 :', nx2
        print*, "Bz range :", minval(Bz0)*unit_magneticfield*Bzmax,maxval(Bz0)*unit_magneticfield*Bzmax
      ! do i_nx=1,5
      !Before being rescaled by calc_lin_fff
      !   print*, Bz0(i_nx,1)*unit_magneticfield*Bzmax
      ! enddo
      endif
      firstusrglobaldata=.false.
    endif

  end subroutine initglobaldata_usr

  !> initialize solar atmosphere table in a vertical line through the global domain
  subroutine inithdstatic
    use mod_global_parameters

    double precision :: Ta(jmax),gg(jmax)
    double precision :: rpho,Tpho,Ttop,htra,wtra,Ttr,Fc,k_para
    double precision :: res,pb,rhob,invT
    integer :: j,na,ibc,btlevel

    rpho=1.151d15/unit_numberdensity ! number density at the bottom relaxla
    Tpho=8.d3/unit_temperature ! temperature of chromosphere
    Ttop=1.5d6/unit_temperature ! estimated temperature in the top
    htra=2.d8/unit_length ! height of initial transition region
    wtra=2.d7/unit_length ! width of initial transition region
    htra=0.2d0           ! height of initial transition region
    wtra=0.02d0          ! width of initial transition region
    Ttr=1.6d5/unit_temperature ! lowest temperature of upper profile
    Fc=2.d5/unit_pressure/unit_velocity  ! constant thermal conduction flux
    ! Spitzer thermal conductivity with cgs units
    k_para=8.d-7*unit_temperature**3.5d0/unit_length/unit_density/unit_velocity**3
    !! set T distribution with height
    do j=1,jmax
       ya(j)=(dble(j)-0.5d0)*dr-gzone
       if(ya(j)>htra) then
         Ta(j)=(3.5d0*Fc/k_para*(ya(j)-htra)+Ttr**3.5d0)**(2.d0/7.d0)
       else
         Ta(j)=Tpho+0.5d0*(Ttop-Tpho)*(tanh((ya(j)-htra-0.027d0)/wtra)+1.d0)
       endif
       gg(j)=usr_grav*(SRadius/(SRadius+ya(j)))**2
    enddo
    !! solution of hydrostatic equation
    ra(1)=rpho
    pa(1)=rpho*Tpho
    !invT=0.d0
    !do j=2,jmax
    !   invT=invT+(gg(j)/Ta(j)+gg(j-1)/Ta(j-1))*0.5d0
    !   pa(j)=pa(1)*dexp(invT*dr)
    !   ra(j)=pa(j)/Ta(j)
    !end do
    do j=2,jmax
       pa(j)=(pa(j-1)+dr*(gg(j)+gg(j-1))*ra(j-1)/4.d0)/(one-dr*(gg(j)+gg(j-1))/&
              Ta(j)/4.d0)
       ra(j)=pa(j)/Ta(j)
    end do
    !! initialized rho and p in the fixed bottom boundary
    na=floor(gzone/dr+0.5d0)
    res=gzone-(dble(na)-0.5d0)*dr
    rhob=ra(na)+res/dr*(ra(na+1)-ra(na))
    pb=pa(na)+res/dr*(pa(na+1)-pa(na))
    allocate(rbc(nghostcells))
    allocate(pbc(nghostcells))
    btlevel=refine_max_level
    do ibc=nghostcells,1,-1
      na=floor((gzone-dx(3,btlevel)*(dble(nghostcells-ibc+1)-0.5d0))/dr+0.5d0)
      res=gzone-dx(3,btlevel)*(dble(nghostcells-ibc+1)-0.5d0)-(dble(na)-0.5d0)*dr
      rbc(ibc)=ra(na)+res/dr*(ra(na+1)-ra(na))
      pbc(ibc)=pa(na)+res/dr*(pa(na+1)-pa(na))
    end do

    if (mype==0) then
     print*,'minra',minval(ra)
     print*,'maxTa',Ta(jmax)
     print*,'rhob',rhob
     print*,'pb',pb
    endif

  end subroutine inithdstatic

  subroutine initonegrid_usr(ixI^L,ixO^L,w,x)

    use mod_radiative_cooling

    integer, intent(in)             :: ixI^L, ixO^L
    double precision, intent(in)    :: x(ixI^S,1:ndim)
    double precision, intent(inout) :: w(ixI^S,1:nw)


    double precision :: Bf(ixI^S,1:ndir)
    double precision :: res, delta
    double precision :: rc(ixI^S),radius(ixI^S),Lperp(ixI^S),zeta(ixI^S),wlocal(ixI^S,1:nw)
    double precision :: fsmooth(ixI^S),f0,heatunit

    integer :: ix^D,na
    logical, save :: first=.true.

    if(mype==0 .and. first) then

      write(*,*)'Stable solar atmosphere with a LFFF extrapolated ',&
        'magnetic field from magnetogram'
      first=.false.
    endif

    if(B0field) then
      w(ixO^S,mag(:))=0.d0
    else
      if(stagger_grid .and. mype==0) then
        write(*,*)'Error : Vector potential is not set up : impossible to use stagger_grid'
        ! call b_from_vector_potential(block%ixGs^L,ixI^L,ixO^L,block%ws,x)
        ! call uawsom_face_to_center(ixO^L,block)
      else
        !!HMI lin_FFF
        ! use green function method to extrapolate B
        call calc_lin_fff(ixI^L,ixO^L,Bf,x,lalpha,llift)
        !w(ixO^S,mag(:))=Bf(ixO^S,1:3)
        w(ixO^S,mag(:))=Bf(ixO^S,:)

      end if
    end if
    w(ixO^S,mom(:))=0.d0

    !use ra and pa tables from inithdstatic
    if(uawsom_energy) then
      {do ix^DB=ixOmin^DB,ixOmax^DB\}
         na=floor((x(ix^D,3)-xprobmin3+gzone)/dr+0.5d0)
         res=x(ix^D,3)-xprobmin3+gzone-(dble(na)-0.5d0)*dr
         w(ix^D,rho_)=ra(na)+(one-cos(dpi*res/dr))/two*(ra(na+1)-ra(na))
         w(ix^D,p_)  =pa(na)+(one-cos(dpi*res/dr))/two*(pa(na+1)-pa(na))
      {end do\}
    else if(uawsom_adiab/=0) then
      ! isothermal
      w(ixO^S,rho_)=rhob*dexp(usr_grav*SRadius**2/Tiso*&
                    (1.d0/SRadius-1.d0/(x(ixO^S,3)+SRadius)))
    else
      ! zero beta
      w(ixO^S,rho_)=sum(w(ixO^S,mag(:))**2,dim=ndim+1)
    end if

    if(uawsom_solve_eaux) then
      w(ixO^S,paux_)=w(ixO^S,p_)
    end if

    !!Initial Kink wave energy profile

    ! radius(ixO^S) = 1.d8/unit_length * ((Busr/unit_magneticfield)/((Bf(ixO^S,1)**2.d0 + Bf(ixO^S,2)**2 + Bf(ixO^S,3)**2)**0.5d0))**0.5d0

    ! call get_zeta(w,x,ixI^L,ixO^L,zeta)

    ! Lperp(ixO^S) = (zeta(ixO^S) + 1.d0 - ff)**(3.d0/2.d0)/(1.d0 - ff**(5.d0/2.d0))/&
    !               (zeta(ixO^S) - 1.d0)*3.1622776*(ff*dpi)**0.5d0*radius(ixO^S)


    ! heatunit = unit_pressure/unit_time

    ! f0=1.d-4/heatunit

    ! rc(ixO^S) = f0*dexp(-x(ixO^S,3)/5.d0)

    ! w(ixO^S,wkplus_)  = (0.5d0*rc(ixO^S)*Lperp(ixO^S)*(w(ixO^S,rho_)/(1+ff*zeta(ixO^S)-ff))**0.5d0)**(2.d0/3.d0)
    ! w(ixO^S,wkminus_) = (0.5d0*rc(ixO^S)*Lperp(ixO^S)*(w(ixO^S,rho_)/(1+ff*zeta(ixO^S)-ff))**0.5d0)**(2.d0/3.d0)



    ! w(ixO^S,wkminus_) =1.d-5*dexp(-(x(ixO^S,3)))
    ! w(ixO^S,wkplus_) = 1.d-5*dexp(-(x(ixO^S,3)))

    ! w(ixO^S,wkminus_) =0.d0
    ! w(ixO^S,wkplus_) = 0.d0

    ! w(ixO^S,wAplus_) = 0.d0
    ! w(ixO^S,wAminus_) = 0.d0



    call uawsom_to_conserved(ixI^L,ixO^L,w,x)

  end subroutine initonegrid_usr

  subroutine specialbound_usr(qt,ixI^L,ixO^L,iB,w,x)
    ! special boundary types, user defined
    use mod_global_parameters
    integer, intent(in) :: ixO^L, iB, ixI^L
    double precision, intent(in) :: qt, x(ixI^S,1:ndim)
    double precision, intent(inout) :: w(ixI^S,1:nw)
    double precision :: tmp1(ixI^S),tmp2(ixI^S),pth(ixI^S),Qp(ixI^S)
    double precision :: xlen^D,dxb^D,startpos^D,coeffrho
    double precision :: A(ixI^S,1:ndim)
    double precision :: Bfr(ixI^S,1:ndir)
    integer :: idir,ix^D,ixIM^L,ixOs^L,jxO^L

    if(uawsom_glm) w(ixO^S,psi_)=0.d0

    select case(iB)
     case(1)
       w(ixO^S,mom(1))=-w(ixOmax1+nghostcells:ixOmax1+1:-1,ixOmin2:ixOmax2,ixOmin3:ixOmax3,mom(1))/&
                        w(ixOmax1+nghostcells:ixOmax1+1:-1,ixOmin2:ixOmax2,ixOmin3:ixOmax3,rho_)
       w(ixO^S,mom(2))=-w(ixOmax1+nghostcells:ixOmax1+1:-1,ixOmin2:ixOmax2,ixOmin3:ixOmax3,mom(2))/&
                        w(ixOmax1+nghostcells:ixOmax1+1:-1,ixOmin2:ixOmax2,ixOmin3:ixOmax3,rho_)
       w(ixO^S,mom(3))=-w(ixOmax1+nghostcells:ixOmax1+1:-1,ixOmin2:ixOmax2,ixOmin3:ixOmax3,mom(3))/&
                        w(ixOmax1+nghostcells:ixOmax1+1:-1,ixOmin2:ixOmax2,ixOmin3:ixOmax3,rho_)
       if(stagger_grid) then
         do idir=1,nws
           if(idir==1) cycle
           ixOsmax^D=ixOmax^D;
           ixOsmin^D=ixOmin^D-kr(^D,idir);
           do ix1=ixOsmax1,ixOsmin1,-1
             !block%ws(ix1^%1ixOs^S,idir) = 1.d0/3.d0*&
             !       (-block%ws(ix1+2^%1ixOs^S,idir)&
             !   +4.d0*block%ws(ix1+1^%1ixOs^S,idir))
             block%ws(ix1^%1ixOs^S,idir) = 1.d0/3.d0*&
                    ( block%ws(ix1+3^%1ixOs^S,idir)&
                -5.d0*block%ws(ix1+2^%1ixOs^S,idir)&
                +7.d0*block%ws(ix1+1^%1ixOs^S,idir))
           end do
         end do
         ixOs^L=ixO^L-kr(1,^D);
         jxO^L=ixO^L+nghostcells*kr(1,^D);
         block%ws(ixOs^S,1)=zero
         do ix1=ixOsmax1,ixOsmin1,-1
           call get_divb(w,ixI^L,ixO^L,Qp)
           block%ws(ix1^%1ixOs^S,1)=Qp(ix1+1^%1ixO^S)*block%dvolume(ix1+1^%1ixO^S)&
             /block%surfaceC(ix1^%1ixOs^S,1)
         end do
         call uawsom_face_to_center(ixO^L,block)
       else
         ! 2nd order accuacy constant value extrapolation
         do ix1=ixOmax1,ixOmin1,-1
           w(ix1,ixOmin2:ixOmax2,ixOmin3:ixOmax3,mag(1):mag(3))=(1.0d0/3.0d0)* &
                      (-w(ix1+2,ixOmin2:ixOmax2,ixOmin3:ixOmax3,mag(1):mag(3)) &
                 +4.0d0*w(ix1+1,ixOmin2:ixOmax2,ixOmin3:ixOmax3,mag(1):mag(3)))
         enddo
       end if
       if(uawsom_energy) then
         ixIM^L=ixO^L;
         ixIMmin1=ixOmax1+1;ixIMmax1=ixOmax1+nghostcells;
         call uawsom_get_pthermal(w,x,ixI^L,ixIM^L,pth)
         w(ixO^S,rho_)=w(ixOmax1+nghostcells:ixOmax1+1:-1,ixOmin2:ixOmax2,ixOmin3:ixOmax3,rho_)
         w(ixO^S,p_)=pth(ixOmax1+nghostcells:ixOmax1+1:-1,ixOmin2:ixOmax2,ixOmin3:ixOmax3)
       else if(uawsom_adiab==0) then
         ! zero beta
         w(ixO^S,rho_)=sum(w(ixO^S,mag(:))**2,dim=ndim+1)
       else
         ! isothermal
         w(ixO^S,rho_)=rhob*dexp(usr_grav*SRadius**2/Tiso*&
                       (1.d0/SRadius-1.d0/(x(ixO^S,3)+SRadius)))
       end if
       if(uawsom_solve_eaux) w(ixO^S,paux_)=w(ixO^S,p_)
       call uawsom_to_conserved(ixI^L,ixO^L,w,x)
     case(2)
       w(ixO^S,mom(1))=-w(ixOmin1-1:ixOmin1-nghostcells:-1,ixOmin2:ixOmax2,ixOmin3:ixOmax3,mom(1))/&
                        w(ixOmin1-1:ixOmin1-nghostcells:-1,ixOmin2:ixOmax2,ixOmin3:ixOmax3,rho_)
       w(ixO^S,mom(2))=-w(ixOmin1-1:ixOmin1-nghostcells:-1,ixOmin2:ixOmax2,ixOmin3:ixOmax3,mom(2))/&
                        w(ixOmin1-1:ixOmin1-nghostcells:-1,ixOmin2:ixOmax2,ixOmin3:ixOmax3,rho_)
       w(ixO^S,mom(3))=-w(ixOmin1-1:ixOmin1-nghostcells:-1,ixOmin2:ixOmax2,ixOmin3:ixOmax3,mom(3))/&
                        w(ixOmin1-1:ixOmin1-nghostcells:-1,ixOmin2:ixOmax2,ixOmin3:ixOmax3,rho_)
       if(stagger_grid) then
         do idir=1,nws
           if(idir==1) cycle
           ixOsmax^D=ixOmax^D;
           ixOsmin^D=ixOmin^D-kr(^D,idir);
           do ix1=ixOsmin1,ixOsmax1
             !block%ws(ix1^%1ixOs^S,idir) = 1.d0/3.d0*&
             !       (-block%ws(ix1-2^%1ixOs^S,idir)&
             !   +4.d0*block%ws(ix1-1^%1ixOs^S,idir))
             block%ws(ix1^%1ixOs^S,idir) = 1.d0/3.d0*&
                    ( block%ws(ix1-3^%1ixOs^S,idir)&
                -5.d0*block%ws(ix1-2^%1ixOs^S,idir)&
                +7.d0*block%ws(ix1-1^%1ixOs^S,idir))
           end do
         end do
         ixOs^L=ixO^L;
         jxO^L=ixO^L-nghostcells*kr(1,^D);
         block%ws(ixOs^S,1)=zero
         do ix1=ixOsmin1,ixOsmax1
           call get_divb(w,ixI^L,ixO^L,Qp)
           block%ws(ix1^%1ixOs^S,1)=-Qp(ix1^%1ixO^S)*block%dvolume(ix1^%1ixO^S)&
             /block%surfaceC(ix1^%1ixOs^S,1)
         end do
         call uawsom_face_to_center(ixO^L,block)
       else
         ! 2nd order accuacy constant value extrapolation
         do ix1=ixOmin1,ixOmax1
           w(ix1,ixOmin2:ixOmax2,ixOmin3:ixOmax3,mag(1):mag(3))=(1.0d0/3.0d0)* &
                      (-w(ix1-2,ixOmin2:ixOmax2,ixOmin3:ixOmax3,mag(1):mag(3)) &
                 +4.0d0*w(ix1-1,ixOmin2:ixOmax2,ixOmin3:ixOmax3,mag(1):mag(3)))
         enddo
       end if
       if(uawsom_energy) then
         ixIM^L=ixO^L;
         ixIMmin1=ixOmin1-nghostcells;ixIMmax1=ixOmin1-1;
         call uawsom_get_pthermal(w,x,ixI^L,ixIM^L,pth)
         w(ixO^S,rho_)=w(ixOmin1-1:ixOmin1-nghostcells:-1,ixOmin2:ixOmax2,ixOmin3:ixOmax3,rho_)
         w(ixO^S,p_)=pth(ixOmin1-1:ixOmin1-nghostcells:-1,ixOmin2:ixOmax2,ixOmin3:ixOmax3)
       else if(uawsom_adiab==0) then
         ! zero beta
         w(ixO^S,rho_)=sum(w(ixO^S,mag(:))**2,dim=ndim+1)
       else
         w(ixO^S,rho_)=rhob*dexp(usr_grav*SRadius**2/Tiso*&
                       (1.d0/SRadius-1.d0/(x(ixO^S,3)+SRadius)))
       end if
       if(uawsom_solve_eaux) w(ixO^S,paux_)=w(ixO^S,p_)
       call uawsom_to_conserved(ixI^L,ixO^L,w,x)
     case(3)
       w(ixO^S,mom(1))=-w(ixOmin1:ixOmax1,ixOmax2+nghostcells:ixOmax2+1:-1,ixOmin3:ixOmax3,mom(1))/&
                        w(ixOmin1:ixOmax1,ixOmax2+nghostcells:ixOmax2+1:-1,ixOmin3:ixOmax3,rho_)
       w(ixO^S,mom(2))=-w(ixOmin1:ixOmax1,ixOmax2+nghostcells:ixOmax2+1:-1,ixOmin3:ixOmax3,mom(2))/&
                        w(ixOmin1:ixOmax1,ixOmax2+nghostcells:ixOmax2+1:-1,ixOmin3:ixOmax3,rho_)
       w(ixO^S,mom(3))=-w(ixOmin1:ixOmax1,ixOmax2+nghostcells:ixOmax2+1:-1,ixOmin3:ixOmax3,mom(3))/&
                        w(ixOmin1:ixOmax1,ixOmax2+nghostcells:ixOmax2+1:-1,ixOmin3:ixOmax3,rho_)
       if(stagger_grid) then
         do idir=1,nws
           if(idir==2) cycle
           ixOsmax^D=ixOmax^D;
           ixOsmin^D=ixOmin^D-kr(^D,idir);
           do ix2=ixOsmax2,ixOsmin2,-1
             !block%ws(ix2^%2ixOs^S,idir) = 1.d0/3.d0*&
             !       (-block%ws(ix2+2^%2ixOs^S,idir)&
             !   +4.d0*block%ws(ix2+1^%2ixOs^S,idir))
             block%ws(ix2^%2ixOs^S,idir) = 1.d0/3.d0*&
                    ( block%ws(ix2+3^%2ixOs^S,idir)&
                -5.d0*block%ws(ix2+2^%2ixOs^S,idir)&
                +7.d0*block%ws(ix2+1^%2ixOs^S,idir))
           end do
         end do
         ixOs^L=ixO^L-kr(2,^D);
         jxO^L=ixO^L+nghostcells*kr(2,^D);
         block%ws(ixOs^S,2)=zero
         do ix2=ixOsmax2,ixOsmin2,-1
           call get_divb(w,ixI^L,ixO^L,Qp)
           block%ws(ix2^%2ixOs^S,2)=Qp(ix2+1^%2ixO^S)*block%dvolume(ix2+1^%2ixO^S)&
             /block%surfaceC(ix2^%2ixOs^S,2)
         end do
         call uawsom_face_to_center(ixO^L,block)
       else
         ! 2nd order accuacy constant value extrapolation
         do ix2=ixOmax2,ixOmin2,-1
           w(ixOmin1:ixOmax1,ix2,ixOmin3:ixOmax3,mag(1):mag(3))=(1.0d0/3.0d0)* &
                      (-w(ixOmin1:ixOmax1,ix2+2,ixOmin3:ixOmax3,mag(1):mag(3)) &
                 +4.0d0*w(ixOmin1:ixOmax1,ix2+1,ixOmin3:ixOmax3,mag(1):mag(3)))
         enddo
       end if
       if(uawsom_energy) then
         ixIM^L=ixO^L;
         ixIMmin2=ixOmax2+1;ixIMmax2=ixOmax2+nghostcells;
         call uawsom_get_pthermal(w,x,ixI^L,ixIM^L,pth)
         w(ixO^S,p_)=pth(ixOmin1:ixOmax1,ixOmax2+nghostcells:ixOmax2+1:-1,ixOmin3:ixOmax3)
         w(ixO^S,rho_)=w(ixOmin1:ixOmax1,ixOmax2+nghostcells:ixOmax2+1:-1,ixOmin3:ixOmax3,rho_)
       else if(uawsom_adiab==0) then
         ! zero beta
         w(ixO^S,rho_)=sum(w(ixO^S,mag(:))**2,dim=ndim+1)
       else
         w(ixO^S,rho_)=rhob*dexp(usr_grav*SRadius**2/Tiso*&
                       (1.d0/SRadius-1.d0/(x(ixO^S,3)+SRadius)))
       end if
       if(uawsom_solve_eaux) w(ixO^S,paux_)=w(ixO^S,p_)
       call uawsom_to_conserved(ixI^L,ixO^L,w,x)
     case(4)
       w(ixO^S,mom(1))=-w(ixOmin1:ixOmax1,ixOmin2-1:ixOmin2-nghostcells:-1,ixOmin3:ixOmax3,mom(1))/&
                        w(ixOmin1:ixOmax1,ixOmin2-1:ixOmin2-nghostcells:-1,ixOmin3:ixOmax3,rho_)
       w(ixO^S,mom(2))=-w(ixOmin1:ixOmax1,ixOmin2-1:ixOmin2-nghostcells:-1,ixOmin3:ixOmax3,mom(2))/&
                        w(ixOmin1:ixOmax1,ixOmin2-1:ixOmin2-nghostcells:-1,ixOmin3:ixOmax3,rho_)
       w(ixO^S,mom(3))=-w(ixOmin1:ixOmax1,ixOmin2-1:ixOmin2-nghostcells:-1,ixOmin3:ixOmax3,mom(3))/&
                        w(ixOmin1:ixOmax1,ixOmin2-1:ixOmin2-nghostcells:-1,ixOmin3:ixOmax3,rho_)
       if(stagger_grid) then
         do idir=1,nws
           if(idir==2) cycle
           ixOsmax^D=ixOmax^D;
           ixOsmin^D=ixOmin^D-kr(^D,idir);
           do ix2=ixOsmin2,ixOsmax2
             !block%ws(ix2^%2ixOs^S,idir) = 1.d0/3.d0*&
             !       (-block%ws(ix2-2^%2ixOs^S,idir)&
             !   +4.d0*block%ws(ix2-1^%2ixOs^S,idir))
             block%ws(ix2^%2ixOs^S,idir) = 1.d0/3.d0*&
                    ( block%ws(ix2-3^%2ixOs^S,idir)&
                -5.d0*block%ws(ix2-2^%2ixOs^S,idir)&
                +7.d0*block%ws(ix2-1^%2ixOs^S,idir))
           end do
         end do
         ixOs^L=ixO^L;
         jxO^L=ixO^L-nghostcells*kr(2,^D);
         block%ws(ixOs^S,2)=zero
         do ix2=ixOsmin2,ixOsmax2
           call get_divb(w,ixI^L,ixO^L,Qp)
           block%ws(ix2^%2ixOs^S,2)=-Qp(ix2^%2ixO^S)*block%dvolume(ix2^%2ixO^S)&
             /block%surfaceC(ix2^%2ixOs^S,2)
         end do
         call uawsom_face_to_center(ixO^L,block)
       else
         ! 2nd order accuacy constant value extrapolation
         do ix2=ixOmin2,ixOmax2
           w(ixOmin1:ixOmax1,ix2,ixOmin3:ixOmax3,mag(1):mag(3))=(1.0d0/3.0d0)* &
                       (-w(ixOmin1:ixOmax1,ix2-2,ixOmin3:ixOmax3,mag(1):mag(3))&
                  +4.0d0*w(ixOmin1:ixOmax1,ix2-1,ixOmin3:ixOmax3,mag(1):mag(3)))
         enddo
       end if
       if(uawsom_energy) then
         ixIM^L=ixO^L;
         ixIMmin2=ixOmin2-nghostcells;ixIMmax2=ixOmin2-1;
         call uawsom_get_pthermal(w,x,ixI^L,ixIM^L,pth)
         w(ixO^S,p_)=pth(ixOmin1:ixOmax1,ixOmin2-1:ixOmin2-nghostcells:-1,ixOmin3:ixOmax3)
         w(ixO^S,rho_)=w(ixOmin1:ixOmax1,ixOmin2-1:ixOmin2-nghostcells:-1,ixOmin3:ixOmax3,rho_)
       else if(uawsom_adiab==0) then
         ! zero beta
         w(ixO^S,rho_)=sum(w(ixO^S,mag(:))**2,dim=ndim+1)
       else
         w(ixO^S,rho_)=rhob*dexp(usr_grav*SRadius**2/Tiso*&
                       (1.d0/SRadius-1.d0/(x(ixO^S,3)+SRadius)))
       end if
       if(uawsom_solve_eaux) w(ixO^S,paux_)=w(ixO^S,p_)
       call uawsom_to_conserved(ixI^L,ixO^L,w,x)
     case(5)

       w(ixO^S,mom(1))=-w(ixOmin1:ixOmax1,ixOmin2:ixOmax2,ixOmax3+nghostcells:ixOmax3+1:-1,mom(1))/&
                        w(ixOmin1:ixOmax1,ixOmin2:ixOmax2,ixOmax3+nghostcells:ixOmax3+1:-1,rho_)
       w(ixO^S,mom(2))=-w(ixOmin1:ixOmax1,ixOmin2:ixOmax2,ixOmax3+nghostcells:ixOmax3+1:-1,mom(2))/&
                        w(ixOmin1:ixOmax1,ixOmin2:ixOmax2,ixOmax3+nghostcells:ixOmax3+1:-1,rho_)
       w(ixO^S,mom(3))=-w(ixOmin1:ixOmax1,ixOmin2:ixOmax2,ixOmax3+nghostcells:ixOmax3+1:-1,mom(3))/&
                        w(ixOmin1:ixOmax1,ixOmin2:ixOmax2,ixOmax3+nghostcells:ixOmax3+1:-1,rho_)
       if(stagger_grid) then
         do idir=1,nws
           if(idir==3) cycle
             ixOsmax^D=ixOmax^D;
             ixOsmin^D=ixOmin^D-kr(^D,idir);
             do ix3=ixOsmax3,ixOsmin3,-1
               ! 3 one-sided equal gradient
               block%ws(ix3^%3ixOs^S,idir) = 1.d0/11.d0*&
                  ( -2.d0*block%ws(ix3+4^%3ixOs^S,idir)&
                   +11.d0*block%ws(ix3+3^%3ixOs^S,idir)&
                   -27.d0*block%ws(ix3+2^%3ixOs^S,idir)&
                   +29.d0*block%ws(ix3+1^%3ixOs^S,idir))
             end do
         end do
         ixOs^L=ixO^L-kr(3,^D);
         jxO^L=ixO^L+nghostcells*kr(3,^D);
         block%ws(ixOs^S,3)=zero
         do ix3=ixOsmax3,ixOsmin3,-1
           call get_divb(w,ixI^L,ixO^L,Qp)
           block%ws(ix3^%3ixOs^S,3)=Qp(ix3+1^%3ixO^S)*block%dvolume(ix3+1^%3ixO^S)&
             /block%surfaceC(ix3^%3ixOs^S,3)
         end do
         call uawsom_face_to_center(ixO^L,block)
       else
         ! 4th order accuacy constant value extrapolation
         do ix3=ixOmax3,ixOmin3,-1
           w(ixOmin1:ixOmax1,ixOmin2:ixOmax2,ix3,mag(1):mag(3))=(1.0d0/25.0d0)* &
                ( -3.0d0*w(ixOmin1:ixOmax1,ixOmin2:ixOmax2,ix3+4,mag(1):mag(3)) &
                 +16.0d0*w(ixOmin1:ixOmax1,ixOmin2:ixOmax2,ix3+3,mag(1):mag(3)) &
                 -36.0d0*w(ixOmin1:ixOmax1,ixOmin2:ixOmax2,ix3+2,mag(1):mag(3)) &
                 +48.0d0*w(ixOmin1:ixOmax1,ixOmin2:ixOmax2,ix3+1,mag(1):mag(3)))
         enddo
       end if
       if(uawsom_energy) then
         do ix3=ixOmin3,ixOmax3
           w(ixOmin1:ixOmax1,ixOmin2:ixOmax2,ix3,rho_)=rbc(ix3)
           w(ixOmin1:ixOmax1,ixOmin2:ixOmax2,ix3,p_)=pbc(ix3)
         enddo
       else if(uawsom_adiab==0) then
         ! zero beta
         w(ixO^S,rho_)=sum(w(ixO^S,mag(:))**2,dim=ndim+1)
       else
         w(ixO^S,rho_)=rhob*dexp(usr_grav*SRadius**2/Tiso*&
                       (1.d0/SRadius-1.d0/(x(ixO^S,3)+SRadius)))
       end if
       if(uawsom_solve_eaux) w(ixO^S,paux_)=w(ixO^S,p_)

      ! !injection according to density (as AWSoM), need to put this after density BC.(correct)

      !  do ix1 = ixOmin1,ixOmax1
      !   do ix2 = ixOmin2,ixOmax2
      !    do ix3 = ixOmin3,ixOmax3 !ghost cells ix3 =1,2 for iB =5
      !      if (w(ix1,ix2,ix3,mag(3)) < 0.0d0) then

      !        !w(ix1,ix2,ix3,wkplus_) = 1.67d-1 !5.3 10^-3 J/m^3 from MAX 2025
      !        w(ix1,ix2,ix3,wkminus_) = w(ix1,ix2,ixOmax3+1,wkminus_) !> open boundary condition

      !      elseif (w(ix1,ix2,ix3,mag(3)) > 0.0d0) then

      !        !w(ix1,ix2,ix3,wkminus_) = 1.67d-1
      !        w(ix1,ix2,ix3,wkplus_) = w(ix1,ix2,ixOmax3+1,wkplus_)

      !      end if
      !    end do
      !   end do
      !  end do

      call uawsom_to_conserved(ixI^L,ixO^L,w,x)
     case(6)
       w(ixO^S,mom(1))=w(ixOmin1:ixOmax1,ixOmin2:ixOmax2,ixOmin3-1:ixOmin3-nghostcells:-1,mom(1))/&
                       w(ixOmin1:ixOmax1,ixOmin2:ixOmax2,ixOmin3-1:ixOmin3-nghostcells:-1,rho_)
       w(ixO^S,mom(2))=w(ixOmin1:ixOmax1,ixOmin2:ixOmax2,ixOmin3-1:ixOmin3-nghostcells:-1,mom(2))/&
                       w(ixOmin1:ixOmax1,ixOmin2:ixOmax2,ixOmin3-1:ixOmin3-nghostcells:-1,rho_)
       w(ixO^S,mom(3))=w(ixOmin1:ixOmax1,ixOmin2:ixOmax2,ixOmin3-1:ixOmin3-nghostcells:-1,mom(3))/&
                       w(ixOmin1:ixOmax1,ixOmin2:ixOmax2,ixOmin3-1:ixOmin3-nghostcells:-1,rho_)
       if(stagger_grid) then
         do idir=1,nws
           if(idir==3) cycle
           ixOsmax^D=ixOmax^D;
           ixOsmin^D=ixOmin^D-kr(^D,idir);
           do ix3=ixOsmin3,ixOsmax3
             block%ws(ix3^%3ixOs^S,idir) = 1.d0/3.d0*&
                    ( block%ws(ix3-3^%3ixOs^S,idir)&
                -5.d0*block%ws(ix3-2^%3ixOs^S,idir)&
                +7.d0*block%ws(ix3-1^%3ixOs^S,idir))
             !block%ws(ix3^%3ixOs^S,idir) = 1.d0/11.d0*&
             !   (+2.d0*block%ws(ix3-3^%3ixOs^S,idir)&
             !    -9.d0*block%ws(ix3-2^%3ixOs^S,idir)&
             !   +18.d0*block%ws(ix3-1^%3ixOs^S,idir))
           end do
         end do
         ixOs^L=ixO^L;
         jxO^L=ixO^L-nghostcells*kr(3,^D);
         block%ws(ixOs^S,3)=zero
         do ix3=ixOsmin3,ixOsmax3
           call get_divb(w,ixI^L,ixO^L,Qp)
           block%ws(ix3^%3ixOs^S,3)=-Qp(ix3^%3ixO^S)*block%dvolume(ix3^%3ixO^S)&
             /block%surfaceC(ix3^%3ixOs^S,3)
         end do
         call uawsom_face_to_center(ixO^L,block)
       else
         ! 2nd order accuacy constant value extrapolation
         do ix3=ixOmin3,ixOmax3
           w(ixOmin1:ixOmax1,ixOmin2:ixOmax2,ix3,mag(1):mag(3))=(1.0d0/3.0d0)* &
                 (     -w(ixOmin1:ixOmax1,ixOmin2:ixOmax2,ix3-2,mag(1):mag(3)) &
                  +4.d0*w(ixOmin1:ixOmax1,ixOmin2:ixOmax2,ix3-1,mag(1):mag(3)))
         enddo
       end if
       if(uawsom_energy) then
         ixIM^L=ixO^L;
         ixIMmin3=ixOmin3-1;ixIMmax3=ixOmax3;
         call getggrav(tmp1,ixI^L,ixIM^L,x)
         ixIMmin3=ixOmin3-1;ixIMmax3=ixOmin3-1;
         call uawsom_get_pthermal(w,x,ixI^L,ixIM^L,pth)
         pth(ixOmin3-1^%3ixO^S)=pth(ixOmin3-1^%3ixO^S)/w(ixOmin3-1^%3ixO^S,rho_)
         where(pth(ixOmin3-1^%3ixO^S)<1.618d0)
           pth(ixOmin3-1^%3ixO^S)=1.618d0
         end where
         tmp2=0.d0
         do ix3=ixOmin3,ixOmax3
           tmp2(ixOmin3^%3ixO^S)=tmp2(ixOmin3^%3ixO^S)+0.5d0*(tmp1(ix3-1^%3ixO^S)+tmp1(ix3^%3ixO^S))/pth(ixOmin3-1^%3ixO^S)
           w(ix3^%3ixO^S,rho_)=w(ixOmin3-1^%3ixO^S,rho_)*dexp(tmp2(ixOmin3^%3ixO^S)*dxlevel(3))
           w(ix3^%3ixO^S,p_)=w(ix3^%3ixO^S,rho_)*pth(ixOmin3-1^%3ixO^S)
         enddo
       else if(uawsom_adiab==0) then
         ! zero beta
         w(ixO^S,rho_)=sum(w(ixO^S,mag(:))**2,dim=ndim+1)
       else
         coeffrho=usr_grav*SRadius**2/Tiso
         do ix3=ixOmin3,ixOmax3
           w(ix3^%3ixO^S,rho_)=w(ixOmin3-1^%3ixO^S,rho_)*dexp(coeffrho*(1.d0/(SRadius+&
           x(ixOmin3-1^%3ixO^S,3))-1.d0/(SRadius+x(ix3^%3ixO^S,3))))
         enddo
       end if
       if(uawsom_solve_eaux) w(ixO^S,paux_)=w(ixO^S,p_)
       call uawsom_to_conserved(ixI^L,ixO^L,w,x)
     case default
      call mpistop("Special boundary is not defined for this region")
    end select
  end subroutine specialbound_usr

  subroutine init_b_fff_data(magnetogramname,qLunit,qBunit)
    use mod_global_parameters

    double precision, intent(in) :: qLunit,qBunit
    double precision :: xc1,xc2,dxm1,dxm2
    integer, dimension(MPI_STATUS_SIZE) :: statuss
    integer :: file_handle,i
    character(len=*), intent(in) :: magnetogramname
    logical :: aexist
    ! nx1,nx2 are numbers of cells for each direction
    ! xc1,xc2 are coordinates of the central point of the magnetogram
    ! dxm1,dxm2 are cell sizes for each direction
    ! Bz0 is the 2D Bz magnetogram
    inquire(file=magnetogramname,exist=aexist)
    if(.not. aexist) then
      if(mype==0) write(*,'(2a)') "can not find file:",magnetogramname
      call mpistop("no input magnetogram----init_b_fff_data")
    end if
    call MPI_FILE_OPEN(icomm,magnetogramname,MPI_MODE_RDONLY,MPI_INFO_NULL,&
                       file_handle,ierrmpi)
    call MPI_FILE_READ_ALL(file_handle,nx1,1,MPI_INTEGER,statuss,ierrmpi)
    call MPI_FILE_READ_ALL(file_handle,nx2,1,MPI_INTEGER,statuss,ierrmpi)
    allocate(Bz0(nx1,nx2))
    call MPI_FILE_READ_ALL(file_handle,xc1,1,MPI_DOUBLE_PRECISION,statuss,ierrmpi)
    call MPI_FILE_READ_ALL(file_handle,xc2,1,MPI_DOUBLE_PRECISION,statuss,ierrmpi)
    call MPI_FILE_READ_ALL(file_handle,dxm1,1,MPI_DOUBLE_PRECISION,statuss,ierrmpi)
    call MPI_FILE_READ_ALL(file_handle,dxm2,1,MPI_DOUBLE_PRECISION,statuss,ierrmpi)
    call MPI_FILE_READ_ALL(file_handle,Bz0,nx1*nx2,MPI_DOUBLE_PRECISION,&
                           statuss,ierrmpi)
    call MPI_FILE_CLOSE(file_handle,ierrmpi)
    allocate(xa1(nx1))
    allocate(xa2(nx2))
    do i=1,nx1
      xa1(i) = xc1 + (dble(i) - dble(nx1)/2.d0 - 0.5d0)*dxm1
    enddo
    do i=1,nx2
      xa2(i) = xc2 + (dble(i) - dble(nx2)/2.d0 - 0.5d0)*dxm2
    enddo
    ! declare and define global variables Lunit and Bunit to be your length unit in
    ! cm and magnetic strength unit in Gauss first
    dxm1=dxm1/qLunit
    dxm2=dxm2/qLunit
    xa1=xa1/qLunit
    xa2=xa2/qLunit
    darea=dxm1*dxm2
    Bz0=Bz0/qBunit
    Bzmax=maxval(dabs(Bz0(:,:)))

    ! normalize b
    Bz0=Bz0/Bzmax
    if(mype==0) then
      print*,'magnetogram xrange:',minval(xa1),maxval(xa1)
      print*,'magnetogram yrange:',minval(xa2),maxval(xa2)
    end if

    if(mype==0) then
      print*,'extrapolating 3D force-free field from an observed Bz '
      print*,'magnetogram of',nx1,'by',nx2,'pixels. Bzmax=',Bzmax
    endif

  end subroutine init_b_fff_data

  subroutine calc_lin_fff(ixI^L,ixO^L,Bf,x,alpha,zshift,idir)
  ! PURPOSE:
  ! Calculation to determine linear FFF from the field on
  ! the lower boundary (Chiu and Hilton 1977 ApJ 212,873).
  ! NOTE: Only works for Cartesian coordinates
  ! INPUT: Bf,x
  ! OUTPUT: updated b in w
    use mod_global_parameters

    integer, intent(in) :: ixI^L, ixO^L
    integer, optional, intent(in) :: idir
    double precision, intent(in) :: x(ixI^S,1:ndim),alpha,zshift
    double precision, intent(inout) :: Bf(ixI^S,1:ndir)

    double precision, dimension(ixO^S) :: cos_az,sin_az,zk,bigr,r,r2,r3,cos_ar,sin_ar,g,dgdz
    double precision :: gx(ixO^S,1:ndim),twopiinv
    integer :: idim,ixp1,ixp2
    double precision :: Bz_min_local,Bz_min_global,Bz_max_local,Bz_max_global

    Bf=0.d0
    twopiinv = 0.5d0/dpi*Bzmax*darea
    ! get cos and sin arrays
    zk(ixO^S)=x(ixO^S,3)-xprobmin3+zshift
    cos_az(ixO^S)=dcos(alpha*zk(ixO^S))
    sin_az(ixO^S)=dsin(alpha*zk(ixO^S))
    ! looping Bz0 pixels
    do ixp2=1,nx2
      do ixp1=1,nx1
        bigr(ixO^S)=dsqrt((x(ixO^S,1)-xa1(ixp1))**2+&
                          (x(ixO^S,2)-xa2(ixp2))**2)
        r2=bigr**2+zk**2
        r=dsqrt(r2)
        r3=r**3
        cos_ar=dcos(alpha*r)
        sin_ar=dsin(alpha*r)
        where(bigr/=0.d0)
          bigr=1.d0/bigr
        end where
        where(r/=0.d0)
          r=1.d0/r
        end where
        where(r2/=0.d0)
          r2=1.d0/r2
        end where
        where(r3/=0.d0)
          r3=1.d0/r3
        end where
        g=(zk*cos_ar*r-cos_az)*bigr
        dgdz=(cos_ar*(r-zk**2*r3)-alpha*zk**2*sin_ar*r2+alpha*sin_az)*bigr
        do idim=1,ndim
          if(present(idir).and.idim/=idir) cycle
          select case(idim)
          case(1)
            Bf(ixO^S,1)=Bf(ixO^S,1)+Bz0(ixp1,ixp2)*((x(ixO^S,1)-xa1(ixp1))*dgdz(ixO^S)&
                     +alpha*g(ixO^S)*(x(ixO^S,2)-xa2(ixp2)))*bigr(ixO^S)
          case(2)
            Bf(ixO^S,2)=Bf(ixO^S,2)+Bz0(ixp1,ixp2)*((x(ixO^S,2)-xa2(ixp2))*dgdz(ixO^S)&
                     -alpha*g(ixO^S)*(x(ixO^S,1)-xa1(ixp1)))*bigr(ixO^S)
          case(3)
            Bf(ixO^S,3)=Bf(ixO^S,3)+Bz0(ixp1,ixp2)*(zk(ixO^S)*cos_ar(ixO^S)*r3(ixO^S)+alpha*&
                                        zk(ixO^S)*sin_ar(ixO^S)*r2(ixO^S))
          end select
        end do
      end do
    end do
    Bf(ixO^S,:)=Bf(ixO^S,:)*twopiinv

    ! Bz_min_local = minval(Bf(ixO^S, 3))
    ! Bz_max_local = maxval(Bf(ixO^S, 3))

    ! call MPI_Allreduce(Bz_min_local, Bz_min_global, 1, &
    !                MPI_DOUBLE_PRECISION, MPI_MIN, MPI_COMM_WORLD, ierrmpi)
    ! call MPI_Allreduce(Bz_max_local, Bz_max_global, 1, &
    !                MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, ierrmpi)

    ! if (mype == 0) then
    !   print*, 'Bfz min, max =', Bz_min_global, Bz_max_global
    ! endif
    ! if(mype==0) then
    !   print*,' Bz_0(x,y) min,max = ',minval(Bf(ixO^S,3))),maxval(Bf(ixO^S,3)))
    ! endif


  end subroutine calc_lin_fff

  subroutine getggrav(ggrid,ixI^L,ixO^L,x)
    use mod_global_parameters
    integer, intent(in)             :: ixI^L, ixO^L
    double precision, intent(in)    :: x(ixI^S,1:ndim)
    double precision, intent(out)   :: ggrid(ixI^S)

    ggrid(ixO^S)=usr_grav*(SRadius/(SRadius+x(ixO^S,3)))**2
  end subroutine

  !==============================================================================
  ! Purpose: get gravity field
  !==============================================================================
  subroutine gravity(ixI^L,ixO^L,wCT,x,gravity_field)
    use mod_global_parameters
    integer, intent(in)             :: ixI^L, ixO^L
    double precision, intent(in)    :: x(ixI^S,1:ndim)
    double precision, intent(in)    :: wCT(ixI^S,1:nw)
    double precision, intent(out)   :: gravity_field(ixI^S,ndim)
    double precision                :: ggrid(ixI^S)

    gravity_field=0.d0
    call getggrav(ggrid,ixI^L,ixO^L,x)
    gravity_field(ixO^S,3)=ggrid(ixO^S)
  end subroutine gravity


  !  subroutine specialsource(qdt,ixI^L,ixO^L,iw^LIM,qtC,wCT,qt,w,x)
  !   use mod_global_parameters

  !   integer, intent(in)             :: ixI^L, ixO^L, iw^LIM
  !   double precision, intent(in)    :: qdt, qtC, qt, x(ixI^S,1:ndim), wCT(ixI^S,1:nw)
  !   double precision, intent(inout) :: w(ixI^S,1:nw)
  !   double precision :: Av(ixI^S,1:ndim)
  !   double precision :: Bfr(ixI^S,1:ndir),delta_wk(ixI^S)
  !   double precision                ::sigma,mu,A

  !   mu = 0.5d0
  !   sigma = 0.03d0
  !   !A = 1.67d-1*50.d0**(2.d0/3.d0)
  !   A = 1.67d-1


  !   delta_wk(ixO^S) = A*dexp(-(x(ixO^S,3)-mu)**2d0/sigma**2)


  !   where (w(ixO^S,mag(3))  < 0.0d0)

  !     w(ixO^S,wkplus_) = w(ixO^S,wkplus_) + qdt*delta_wk(ixO^S)
  !     w(ixO^S,e_)      = w(ixO^S,e_)      + qdt*delta_wk(ixO^S)

  !   elsewhere (w(ixO^S,mag(3)) > 0.0d0)

  !     w(ixO^S,wkminus_)= w(ixO^S,wkminus_) + qdt*delta_wk(ixO^S)
  !     w(ixO^S,e_)      = w(ixO^S,e_)       + qdt*delta_wk(ixO^S)

  !   end where

  !   if(uawsom_solve_eaux) then
  !     where (w(ixO^S,mag(3)) < 0.0d0)
  !       w(ixO^S,eaux_) = w(ixO^S,eaux_) + qdt*delta_wk(ixO^S)
  !     elsewhere (w(ixO^S,mag(3)) > 0.0d0)
  !       w(ixO^S,eaux_) = w(ixO^S,eaux_) + qdt*delta_wk(ixO^S)
  !     end where
  !   end if

  ! end subroutine specialsource

  subroutine specialsource(qdt,ixI^L,ixO^L,iw^LIM,qtC,wCT,qt,w,x)
    use mod_global_parameters

    integer, intent(in) :: ixI^L, ixO^L, iw^LIM
    double precision, intent(in) :: qdt, qtC, qt, x(ixI^S,1:ndim), wCT(ixI^S,1:nw)
    double precision, intent(inout) :: w(ixI^S,1:nw)

    double precision :: lQgrid(ixI^S),bQgrid(ixI^S)

    ! !! add global background heating bQ
    call getbQ(bQgrid,ixI^L,ixO^L,qtC,wCT,x)
    w(ixO^S,e_)=w(ixO^S,e_)+qdt*bQgrid(ixO^S)
    if(uawsom_solve_eaux) w(ixO^S,eaux_)=w(ixO^S,eaux_)+qdt*bQgrid(ixO^S)

  end subroutine specialsource


  subroutine getbQ(bQgrid,ixI^L,ixO^L,qt,w,x)
    use mod_global_parameters
   ! calculate background heating bQ
    integer, intent(in) :: ixI^L, ixO^L
    double precision, intent(in) :: qt, x(ixI^S,1:ndim), w(ixI^S,1:nw)

    double precision :: bQgrid(ixI^S),bQ0,heatunit

    heatunit = unit_pressure/unit_time

    !> temporal distribution
    !> initially a little bit higher to prevent condensation
    if(qt .lt. 10) then
      bQ0=4.d-4/heatunit
    else if(qt .lt. 20) then
      bQ0=3.d-4/heatunit
    else if(qt .lt. 30) then
      bQ0=2.d-4/heatunit
    else
      bQ0=1.d-4/heatunit
    end if

    ! spatial distribution
    bQgrid(ixO^S)=bQ0*dexp(-x(ixO^S,3)/5.d0)

  end subroutine getbQ

  !==============================================================================
  ! Purpose: Enforce additional refinement or coarsening. One can use the
  !          coordinate info in x and/or time qt=t_n and w(t_n) values w.
  !==============================================================================
    subroutine special_refine_grid(igrid,level,ixI^L,ixO^L,qt,w,x,refine,coarsen)
    use mod_global_parameters

    integer, intent(in) :: igrid, level, ixI^L, ixO^L
    double precision, intent(in) :: qt, w(ixI^S,1:nw), x(ixI^S,1:ndim)
    integer, intent(inout) :: refine, coarsen

    ! fix the bottom layer to the highest level
    if (block%is_physical_boundary(5)) then
      refine=1
      coarsen=-1
    endif
  end subroutine special_refine_grid

  subroutine specialset_B0(ixI^L,ixO^L,x,wB0)
  ! Here add a steady Linear force free field from loaded magnetogram

    integer, intent(in)           :: ixI^L,ixO^L
    double precision, intent(in)  :: x(ixI^S,1:ndim)
    double precision, intent(inout) :: wB0(ixI^S,1:ndir)


    !> normalized when divided by Bzmax in mod_llff module
    call  calc_lin_fff(ixI^L,ixO^L,wB0,x,lalpha,llift)

  end subroutine specialset_B0

  subroutine set_output_vars(ixI^L,ixO^L,qt,w,x)
    use mod_radiative_cooling
    use mod_thermal_conduction
    use mod_global_parameters
    integer, intent(in)             :: ixI^L,ixO^L
    double precision, intent(in)    :: qt,x(ixI^S,1:ndim)
    double precision, intent(inout) :: w(ixI^S,1:nw)

    double precision :: wlocal(ixI^S,1:nw),Te(ixI^S),pth(ixI^S),B2(ixI^S),Btotal(ixI^S,1:ndir)
    double precision :: Bmag(ixI^S),pmag(ixI^S),divb(ixI^S),curlvec(ixI^S,1:ndir)
    double precision :: rc(ixI^S),tc(ixI^S),ens(ixI^S),loc_heat(ixI^S)
    integer          :: idir,idirmin
    double precision :: zeta(ixI^S), radius(ixI^S), Lperp_AW(ixI^S), Lperp(ixI^S), Gamma_plus(ixI^S), Gamma_minus(ixI^S), factor_zeta(ixI^S)
    integer          :: ix^D

    wlocal(ixI^S,1:nw)=w(ixI^S,1:nw)
    !   output temperature
    call uawsom_get_pthermal(wlocal,x,ixI^L,ixI^L,pth)
    Te(ixO^S)=pth(ixO^S)/w(ixO^S,rho_)
    w(ixO^S,Temp_)=Te(ixO^S)

    do idir=1,ndir
      if(B0field) then
        Btotal(ixI^S,idir)=w(ixI^S,mag(idir))+block%B0(ixI^S,idir,0)
      else
        Btotal(ixI^S,idir)=w(ixI^S,mag(idir))
      endif
    end do
    !   store total magnetic field
    w(ixO^S,b1t_)=Btotal(ixO^S,1)
    w(ixO^S,b2t_)=Btotal(ixO^S,2)
    w(ixO^S,b3t_)=Btotal(ixO^S,3)

    !   B^2
    B2(ixI^S)=sum((Btotal(ixI^S,:))**2,dim=ndim+1)
    Bmag(ixI^S)=(B2(ixI^S))**0.5d0
    w(ixO^S,Bmg_)=Bmag(ixO^S)

    !pmag(ixI^S)=B2(ixI^S)/2.0d0

    !   store current
    call get_current(wlocal,ixI^L,ixO^L,idirmin,curlvec)
    w(ixO^S,j3_)=curlvec(ixO^S,3)

    !    output Alfven wave speed B/sqrt(rho)
    w(ixO^S,Alfv_)=(B2(ixO^S)/w(ixO^S,rho_))**0.5d0

    !    output the sound speed sqrt(gamm p/rho)
    w(ixO^S,vsound_)= sqrt(uawsom_gamma * w(ixO^S,p_)/w(ixO^S,rho_))

    !   output divB1
    call get_divb(wlocal,ixI^L,ixO^L,divb)
    w(ixO^S,divB_)=divb(ixO^S)

    ! output the plasma beta p*2/B**2
    w(ixO^S,beta_)=pth(ixO^S)*two/B2(ixO^S)

    !  store the cooling rate
    if(uawsom_radiative_cooling) call getvar_cooling(ixI^L,ixO^L,wlocal,x,rc,rc_fl)
    w(ixO^S,rad_)=rc(ixO^S)

    ! output thermal conduction TC
    !tc_fl%e_=1
    !call uawsom_sts_set_source_tc_mhd(ixI^L,ixO^L,wlocal,x,tc,.false.,1.d0,1,1,tc_fl)
    !w(ixO^S,thcond_)=tc(ixO^S)
    !tc_fl%e_=e_

    !    output heating rate
    ! call getbQ(ens,ixI^L,ixO^L,global_time,wlocal,x)
    ! w(ixO^S,bQ_)=ens(ixO^S)

    !Damping Length of kink waves
    radius(ixO^S) = 1.d8/unit_length * ((Busr/unit_magneticfield)/Bmag(ixO^S))**0.5d0

    call get_zeta(w,x,ixI^L,ixO^L,zeta)

    Lperp(ixO^S) = (zeta(ixO^S) + 1.d0 - ff)**(3.d0/2.d0)/(1.d0 - ff**(5.d0/2.d0))/&
                  (zeta(ixO^S) - 1.d0)*3.1622776*(ff*dpi)**0.5d0*radius(ixO^S) !/min(pth(ixO^S),1.d0)


    ! w(ixO^S,Qk_)=w(ixO^S,wkplus_)**(3.d0/2.d0)/(w(ixO^S,rho_)/(1+ff*zeta(ixO^S)-ff))**0.5d0/Lperp(ixO^S) +&
    !               w(ixO^S,wkminus_)**(3.d0/2.d0)/(w(ixO^S,rho_)/(1+ff*zeta(ixO^S)-ff))**0.5d0/Lperp(ixO^S)

    w(ixO^S,Qk_)=0.d0


  end subroutine set_output_vars

  subroutine specialvar_output(ixI^L,ixO^L,w,x,normconv)
    use mod_global_parameters
    integer, intent(in)                :: ixI^L,ixO^L
    double precision, intent(in)       :: x(ixI^S,1:ndim)
    double precision                   :: w(ixI^S,nw+nwauxio)
    double precision                   :: normconv(0:nw+nwauxio)
    double precision                   :: tmp(ixI^S),dip(ixI^S),divb(ixI^S),B2(ixI^S)
    double precision, dimension(ixI^S,1:ndir) :: Btotal,qvec,curlvec
    integer                            :: ix^D,idirmin,idims,idir,jdir,kdir

    ! Btotal & B^2
    if(B0field) then
      Btotal(ixI^S,1:ndir)=w(ixI^S,mag(1:ndir))+block%B0(ixI^S,1:ndir,b0i)
    else
      Btotal(ixI^S,1:ndir)=w(ixI^S,mag(1:ndir))
    end if
    B2(ixO^S)=sum((Btotal(ixO^S,:))**2,dim=ndim+1)
    ! output Alfven wave speed B/sqrt(rho)
    w(ixO^S,nw+1)=dsqrt(B2(ixO^S)/w(ixO^S,rho_))
    ! output divB1
    call get_divb(w,ixI^L,ixO^L,divb)
    w(ixO^S,nw+2)=divb(ixO^S)
    ! output the plasma beta p*2/B**2
    call uawsom_get_pthermal(w,x,ixI^L,ixO^L,tmp)
    where(B2(ixO^S)/=0.d0)
      w(ixO^S,nw+3)=2.d0*tmp(ixO^S)/B2(ixO^S)
    else where
      w(ixO^S,nw+3)=0.d0
    end where


  end subroutine specialvar_output

  subroutine specialvarnames_output(varnames)
    use mod_global_parameters
    character(len=*) :: varnames

    varnames='Alfv divB beta'
end subroutine specialvarnames_output


end module mod_usr


