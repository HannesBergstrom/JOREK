module mod_impurity

  use constants

  ! Screening constants for the RE collision operator (Hesslow et al., PPCF 60 074010 (2018), table A1):
  ! ln(1/I_j) with I_j normalized to m_e c^2, and ln(a_bar_j), for charge states 0..Z-1
  real*8,  parameter, private :: lnI_Ar(0:17) = (/ 7.9d0, 7.8d0, 7.6d0, 7.5d0, 7.3d0, 7.2d0, 7.d0, 6.8d0, 6.6d0, &
                                                   6.5d0, 6.4d0, 6.2d0, 6.1d0, 5.9d0, 5.7d0, 5.3d0, 4.7d0, 4.7d0 /)
  real*8,  parameter, private :: lna_Ar(0:17) = (/ 4.6d0, 4.5d0, 4.4d0, 4.4d0, 4.3d0, 4.2d0, 4.1d0, 4.d0, 3.9d0, &
                                                   3.8d0, 3.7d0, 3.6d0, 3.6d0, 3.5d0, 3.3d0, 3.1d0, 2.6d0, 2.5d0 /)
  real*8,  parameter, private :: lnI_Ne(0:9)  = (/ 8.2d0, 8.d0, 7.9d0, 7.7d0, 7.5d0, 7.3d0, 7.d0, 6.6d0, 5.9d0, 5.8d0 /)
  real*8,  parameter, private :: lna_Ne(0:9)  = (/ 4.7d0, 4.6d0, 4.5d0, 4.4d0, 4.3d0, 4.1d0, 4.d0, 3.7d0, 3.2d0, 3.1d0 /)
  integer, parameter          :: n_bg_states_max = 90   !< n_imp_max species x 18 bound charge states

  contains

  !> Partially ionized charge states of the frozen background impurities (nimp_bg) for the RE
  !! avalanche source: coronal equilibrium at the local n_e and T_e. As in the rest of the
  !! background-impurity model, the free-electron density is not modified; quasi-neutrality is
  !! kept by reducing the D+ density, which gives the Z_eff increment dZ_eff.
  !! Only Ar and Ne have the required screening constants.
  subroutine bg_imp_bound_states(ne_SI, Te_eV, n_st, n_j, Z_j, Z0_j, lnI_j, lna_j, dZ_eff)

    use phys_module, only: n_adas, index_main_imp, nimp_bg, imp_type, imp_cor

    implicit none

    real*8,  intent(in)  :: ne_SI           !< Free-electron density [m^-3]
    real*8,  intent(in)  :: Te_eV           !< Electron temperature [eV]
    integer, intent(out) :: n_st            !< Number of states returned
    real*8,  intent(out) :: n_j(:), Z_j(:), Z0_j(:)   !< Density [m^-3], atomic number, charge state
    real*8,  intent(out) :: lnI_j(:), lna_j(:)        !< ln(1/I_j), ln(a_bar_j)
    real*8,  intent(out) :: dZ_eff          !< sum over all states of n_j (Z0_j^2 - Z0_j) / ne_SI

    integer :: i_imp, iz, n_Z
    real*8  :: P(0:18)

    n_st   = 0
    dZ_eff = 0.d0
    if (.not. allocated(imp_cor)) then
      write(*,*) 'ERROR: RE avalanche with background impurities needs ADAS data (use_imp_adas = .t., nimp_bg(1) > 0)'
      stop
    endif
    do i_imp = 1, n_adas
      if (i_imp == index_main_imp .or. nimp_bg(i_imp) <= 0.d0) cycle
      select case (trim(imp_type(i_imp)))
        case ('Ar')
          n_Z = 18
        case ('Ne')
          n_Z = 10
        case default
          write(*,*) 'ERROR: RE avalanche with background impurity ', trim(imp_type(i_imp)), ' not implemented (only Ar, Ne)'
          stop
      end select
      call imp_cor(i_imp)%interp_linear(density=log10(ne_SI), temperature=log10(Te_eV*EL_CHG/K_BOLTZ), p_out=P(0:n_Z))
      do iz = 0, n_Z
        dZ_eff = dZ_eff + nimp_bg(i_imp) * P(iz) * real(iz*iz - iz, 8) / ne_SI
        if (iz == n_Z) cycle   ! fully ionized: no bound electrons
        n_st        = n_st + 1
        n_j(n_st)   = nimp_bg(i_imp) * P(iz)
        Z_j(n_st)   = real(n_Z, 8)
        Z0_j(n_st)  = real(iz, 8)
        if (n_Z == 18) then
          lnI_j(n_st) = lnI_Ar(iz);  lna_j(n_st) = lna_Ar(iz)
        else
          lnI_j(n_st) = lnI_Ne(iz);  lna_j(n_st) = lna_Ne(iz)
        endif
      end do
    end do

  end subroutine bg_imp_bound_states

  subroutine init_imp_adas(my_id)

    use phys_module
    use mod_openadas
    use mod_coronal
    use mod_parameters, only: with_impurities

    implicit none

    integer, intent(in) :: my_id
    integer             :: i

    character(len=512)  :: adas_suffix     !The suffix of adas data file to be read

    ! Temporary variable for charge state distribution
    integer             :: i_T, i_ion
    real*8, allocatable :: dP_imp_dT(:), P_imp(:)
    real*8              :: Z_imp

    if (allocated(imp_adas)) then
      deallocate(imp_adas)
    end if

    allocate (imp_adas(n_adas))  !< Dynamically allocate memeries for adas data

    if (allocated(imp_cor)) then
      deallocate(imp_cor)
    end if

    allocate (imp_cor(n_adas))  !< Dynamically allocate memeries for adas data
    if (nimp_bg(1) .gt. 0 .or. with_impurities) then
      do i=1, n_adas
        select case ( trim(imp_type(i)) )
          case('C')
            adas_suffix = '96_c'
          case('H')
            adas_suffix = '12_h'
          case('D')
            adas_suffix = '12_h' ! We are using the hydrogen data here, in want of deuterium data
          case('Ar')
            adas_suffix = '89_ar'
          case('Ne')
            adas_suffix = '96_ne'
          case('O')
            adas_suffix = '96_o'
          case('W')
            adas_suffix = '50_w'
          case('Be')
            adas_suffix = '96_be'
          case('N')
            adas_suffix = '96_n'	  
          case default
            write(*,*) "Unrecognized species", trim(imp_type(i)), ", terminating."
            adas_suffix = 'none'
            deallocate(imp_cor)
            deallocate(imp_adas)
            stop
        end select

        imp_adas(i) = read_adf11(my_id, trim(adas_suffix),trim(adas_dir))
        imp_cor(i)  = coronal(imp_adas(i))

        
        ! This is to output a coronal equilibrium charge distribution as a
        ! function of temperature assuming constant density
        if (my_id == 0) call output_coronal(imp_cor(i),i)
      end do
    end if

    if (allocated(xtime_radiation)) call tr_deallocate(xtime_radiation,"xtime_radiation",CAT_GRID)
    if (nstep .gt. 0) call tr_allocate(xtime_radiation,1,nstep,"xtime_radiation")
    if (allocated(xtime_rad_power)) call tr_deallocate(xtime_rad_power,"xtime_rad_power",CAT_GRID)
    if (nstep .gt. 0) call tr_allocate(xtime_rad_power,1,nstep,"xtime_rad_power")
    if (allocated(xtime_rad_cooling_power)) call tr_deallocate(xtime_rad_cooling_power,"xtime_rad_cooling_power",CAT_GRID)
    if (nstep .gt. 0) call tr_allocate(xtime_rad_cooling_power,1,nstep,"xtime_rad_cooling_power")
    if (allocated(xtime_E_ion)) call tr_deallocate(xtime_E_ion,"xtime_E_ion",CAT_GRID)
    if (nstep .gt. 0) call tr_allocate(xtime_E_ion,1,nstep,"xtime_E_ion")
    if (allocated(xtime_E_ion_power)) call tr_deallocate(xtime_E_ion_power,"xtime_E_ion_power",CAT_GRID)
    if (nstep .gt. 0) call tr_allocate(xtime_E_ion_power,1,nstep,"xtime_E_ion_power")

  end subroutine init_imp_adas

  subroutine radiation_function(ad,cor, density, temperature, Lrad, dLrad_dTe, dLrad_dNe)

    use phys_module
    use mod_openadas
    use mod_coronal
    use mod_interp_splinear

    implicit none

    type(adf11_all), intent(in) :: ad
    type(coronal), intent(in)   :: cor
    real*8, intent(in)          :: density !< log10 density in m^-3
    real*8, intent(in)          :: temperature !< log10 electron temperature in K

    real*8, intent(out)         :: Lrad ! value of radiation function
    real*8, intent(out), optional :: dLrad_dTe, dLrad_dNe ! derivatives of radiation functioni

    real*8                      :: rad!Local density multiplied radiation function
    real*8                      :: radRB, dradRB_dT, dradRB_dn, radLT, dradLT_dT, dradLT_dn
    real*8, dimension(0:ad%n_Z) :: rad_p, drad_dT, drad_dn
    real*8, dimension(0:cor%n_Z):: p          !< charge state distribution
    real*8, dimension(0:cor%n_Z):: p_Te, p_Ne !< gradient of distribution of charge states (sum = 1) to Te and Ne
    integer :: iz
    
    call cor%interp(density,temperature,rad_out=rad)
    Lrad = rad / (10.0**density) ! This is to recover the radiation coefficient
    if (present(dLrad_dTe) .or. present(dLrad_dNe)) then
      call cor%interp(density,temperature,p_out=p,p_Te_out=p_Te,p_Ne_out=p_Ne)
      do iz=0,ad%n_Z
        call ad%PRB%interp(iz,density,temperature,GRC_out=radRB,dGRC_dT_out=dradRB_dT,dGRC_dn_out=dradRB_dn)
        call ad%PLT%interp(iz,density,temperature,GRC_out=radLT,dGRC_dT_out=dradLT_dT,dGRC_dn_out=dradLT_dn)
        rad_p(iz)   = radRB + radLT
        drad_dT(iz) = dradRB_dT + dradLT_dT
        drad_dn(iz) = dradRB_dn + dradLT_dn
      enddo ! radiation emitted by atoms at level iz
      if (present(dLrad_dTe)) dLrad_dTe = dot_product(p_Te,rad_p) + dot_product(p,drad_dT)
      if (present(dLrad_dNe)) dLrad_dTe = dot_product(p_Ne,rad_p) + dot_product(p,drad_dn)
    end if

  end subroutine radiation_function

  subroutine radiation_function_linear(ad,cor, density, temperature, opt_ju, Lrad, dLrad_dT)

    use phys_module
    use mod_openadas
    use mod_coronal
    use mod_interp_splinear 

    implicit none

    type(adf11_all), intent(in) :: ad
    type(coronal), intent(in)   :: cor
    real*8, intent(in)          :: density !< log10 density in m^-3
    real*8, intent(in)          :: temperature !< log10 electron temperature in K
    logical, intent(in)         :: opt_ju !Convert outputs into jorek units if .true.

    real*8, intent(out)         :: Lrad ! value of radiation function
    real*8, intent(out), optional :: dLrad_dT ! derivative of radiation function wrt. T if with_TiTe=.f. and wrt. Te if with_TiTe=.t.

    real*8                      :: rad!Local density multiplied radiation function
    real*8                      :: radRB, radLT
    real*8, dimension(0:ad%n_Z) :: rad_p, drad_dT, dradRB_dT, dradLT_dT
    real*8, dimension(0:cor%n_Z):: p          !< charge state distribution
    real*8, dimension(0:cor%n_Z):: p_Te       !< gradient of distribution of charge states (sum = 1) to Te and Ne
    integer :: iz
    real*8                      :: coef_rad_imp ! coefficient to transform Lrad from SI to JU 
    
    call cor%interp_linear(density,temperature,rad_out=rad)
    Lrad = rad / (10.0**density) ! This is to recover the radiation coefficient
    if (present(dLrad_dT)) then
      call cor%interp_linear(density,temperature,p_out=p,p_Te_out=p_Te)
      dradRB_dT = ad%PRB%interp_grad_T(density,temperature) !Loglog gradient still!!!
      dradLT_dT = ad%PLT%interp_grad_T(density,temperature) !Loglog gradient still!!!
      do iz=0,ad%n_Z
        radRB     = ad%PRB%interp_linear(iz,density,temperature)
        radLT     = ad%PLT%interp_linear(iz,density,temperature)
        rad_p(iz)   = radRB + radLT
        drad_dT(iz) = dradRB_dT(iz) * radRB / (10.0**temperature) &
                      + dradLT_dT(iz) * radLT / (10.0**temperature) ! Convert to normal gradient
      enddo ! radiation emitted by atoms at level iz     
      if (present(dLrad_dT)) dLrad_dT = dot_product(p_Te,rad_p) + dot_product(p,drad_dT)
    end if

    !---------------------------------------------------------------------------                  
    ! --- Some post-processing to convert units, check NaNs, etc, before output
    !---------------------------------------------------------------------------  
    ! Normalization coefficient for radiation rate from SI units (W.m^3) to JOREK units:
    coef_rad_imp = (GAMMA-1.d0)*MU_ZERO**1.5d0*(central_mass*ATOMIC_MASS_UNIT)**0.5d0 &
                       *(central_density*1.d20)**2.5d0

    if (opt_ju) then !Convert to JOREK units
      Lrad = Lrad * coef_rad_imp
      if (present(dLrad_dT)) then
        ! Convert gradient wrt. to T from 1/K into 1/eV
        dLrad_dT = dLrad_dT * coef_rad_imp *  EL_CHG / K_BOLTZ 
        ! ...and now from 1/eV into 1/(JOREK units)
        if (with_TiTe) then
          dLrad_dT = dLrad_dT / (EL_CHG*MU_ZERO*central_density*1.d20)
        else
          dLrad_dT = dLrad_dT / (2.d0*EL_CHG*MU_ZERO*central_density*1.d20)
        endif
      end if
    end if
    if (Lrad < 0.) then
      Lrad = 0.
      if (present(dLrad_dT)) dLrad_dT = 0.
    end if  
    if (Lrad/=Lrad) then
      write(*,*) "WARNING: Lrad ", Lrad
      stop
    end if
    if (present(dLrad_dT)) then
      if (dLrad_dT/=dLrad_dT) then
        write(*,*) "WARNING: dLrad_dT ", dLrad_dT
        stop
      endif
    end if
  end subroutine radiation_function_linear

  !> This is to output a coronal equilibrium charge distribution as a
  !> function of temperature assuming constant density 10^20/m^3
  !> to a file charge_distribution.dat
  !> plot with gnuplot like
  !> 
  !> set logscale y
  !> p for [i=2:20] 'charge_distribution.dat' u 1:i t ''.(i-2) w l
  subroutine output_coronal(cor,i_imp)
  use phys_module, only: imp_type
  use mod_coronal
  class(coronal), intent(in)      :: cor !< Coronal equilibrium type
  integer, intent(in)             :: i_imp !< Coronal equilibrium type
  
  ! Temporary variable for charge state distribution
  integer             :: i_T, i_ion
  real*8, allocatable :: P_imp(:)
  real*8              :: Te_eV, Lrad
  real*8              :: Z_eff
  character(len=256)  :: filename
  
  
  write (filename,'(a,a)') trim(imp_type(i_imp)), "_charge_distribution.dat"
  open(20,file=trim(filename))
  
  write(20,'(4A22)',advance='no') 'temperature (log10(K))', 'charge states', 'summation', 'effective charge'
  write(20,'(A22)') 'radiation function'
  
  do i_T = 1, size(cor%temperature,1)
    Te_eV = cor%temperature(i_T)
  
    if (allocated(P_imp)) deallocate(P_imp)
  
    allocate(P_imp(0:cor%n_Z))
    call cor%interp(density=20.d0,temperature=Te_eV,p_out=P_imp,z_out=Z_eff,rad_out=Lrad)
    Lrad = Lrad / (1.d20) ! This is to recover the radiation coefficient
    write(20,'(f12.3)',advance='no') Te_eV
    do i_ion = 0, cor%n_Z
      write(20,'(f12.5)',advance='no') P_imp(i_ion)
    end do
    write(20,'(f12.5)',advance='no') sum(P_imp)
    write(20,'(f12.5)',advance='no') Z_eff
    write(20,'(e14.6)') Lrad
  end do
  close (20)

end subroutine output_coronal
end module mod_impurity
