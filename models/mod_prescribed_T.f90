!> Support for a prescribed (not evolved) temperature, T = T(psi_n), with psi_n the normalized
!> n=0 poloidal flux.
!>
!> This is active in model600 when compiled with with_T=.false. (and with_TiTe=.false.).
!> The temperature variable is then removed from the set of unknowns (var_T=0) and, wherever T
!> is needed, it is evaluated from the usual temperature input profile (subroutine temperature,
!> namelist parameters T_0, T_1, T_coef, num_T, ...) using the current n=0 poloidal flux and
!> the current psi_axis / psi_bnd. Thereby the temperature profile follows the plasma if it
!> moves, while it does not react to heating/losses.
!>
!> The temperature is treated explicitly: it is computed from the flux at the beginning of each
!> time step, i.e., the matrix does not contain the coupling psi -> T.
!>
!> The flag prescribed_T is defined for all models (it is .false. whenever T or Ti/Te are
!> evolved), such that model-independent code can use it without preprocessor guards.
module mod_prescribed_T

use mod_parameters, only: var_T, var_psi, with_TiTe

implicit none

private
public :: prescribed_T, prescribed_T_eval, set_T_nodes_from_profile

!> .true. if the temperature is prescribed as a function of psi_n instead of being evolved
logical, parameter :: prescribed_T = (var_T == 0) .and. (.not. with_TiTe)



contains



!> Evaluate the prescribed temperature T(psi_n) and its first and second derivatives with respect
!> to two arbitrary local coordinates (s,t), given psi and Z together with their derivatives with
!> respect to (s,t). The Z-dependence of the profile (private flux region below/above the x-point)
!> is taken into account.
!>
!> To obtain derivatives with respect to (R,Z), pass psi_R, psi_Z, ... as psi_s, psi_t, ... and
!> Z_s=0, Z_t=1, Z_ss=Z_st=Z_tt=0.
subroutine prescribed_T_eval(xpoint2, xcase2, Z_xpoint, psi_axis, psi_bnd,                       &
                             psi, psi_s, psi_t, psi_ss, psi_st, psi_tt,                          &
                             Z,   Z_s,   Z_t,   Z_ss,   Z_st,   Z_tt,                            &
                             T,   T_s,   T_t,   T_ss,   T_st,   T_tt)

  implicit none

  logical, intent(in)  :: xpoint2
  integer, intent(in)  :: xcase2
  real*8,  intent(in)  :: Z_xpoint(2), psi_axis, psi_bnd
  real*8,  intent(in)  :: psi, psi_s, psi_t, psi_ss, psi_st, psi_tt
  real*8,  intent(in)  :: Z,   Z_s,   Z_t,   Z_ss,   Z_st,   Z_tt
  real*8,  intent(out) :: T,   T_s,   T_t,   T_ss,   T_st,   T_tt

  real*8 :: T_p, T_z, T_pp, T_zz, T_pz, d1, d2, d3

  call temperature(xpoint2, xcase2, Z, Z_xpoint, psi, psi_axis, psi_bnd, T,                      &
                   T_p, T_z, T_pp, T_zz, T_pz, d1, d2, d3)

  T_s  = T_p * psi_s + T_z * Z_s
  T_t  = T_p * psi_t + T_z * Z_t

  T_ss = T_pp * psi_s * psi_s + 2.d0 * T_pz * psi_s * Z_s + T_zz * Z_s * Z_s                     &
       + T_p  * psi_ss        + T_z  * Z_ss
  T_st = T_pp * psi_s * psi_t + T_pz * (psi_s * Z_t + psi_t * Z_s) + T_zz * Z_s * Z_t            &
       + T_p  * psi_st        + T_z  * Z_st
  T_tt = T_pp * psi_t * psi_t + 2.d0 * T_pz * psi_t * Z_t + T_zz * Z_t * Z_t                     &
       + T_p  * psi_tt        + T_z  * Z_tt

end subroutine prescribed_T_eval



!> Fill the node values of variable i_var with the prescribed temperature profile T(psi_n),
!> computed from the n=0 component of the poloidal flux stored in the same node list.
!> Only the n=0 harmonic is set; all other harmonics and the deltas of i_var are set to zero.
!>
!> Intended use: converting a with_T=.false. state into a with_T=.true. one (e.g. when restarting
!> a simulation with an evolved temperature). Only implemented for bi-cubic elements (n_order=3).
subroutine set_T_nodes_from_profile(node_list, i_var, xpoint2, xcase2, Z_xpoint, psi_axis, psi_bnd)

  use data_structure, only: type_node_list
  use mod_settings,   only: n_degrees

  implicit none

  type(type_node_list), intent(inout) :: node_list
  integer,              intent(in)    :: i_var
  logical,              intent(in)    :: xpoint2
  integer,              intent(in)    :: xcase2
  real*8,               intent(in)    :: Z_xpoint(2), psi_axis, psi_bnd

  integer :: i
  real*8  :: T, T_s, T_t, T_ss, T_st, T_tt

  if ( (i_var < 1) .or. (i_var > size(node_list%node(1)%values,3)) ) then
    write(*,*) 'ERROR in set_T_nodes_from_profile: illegal variable index ', i_var
    stop
  end if
  if ( n_degrees /= 4 ) then
    write(*,*) 'ERROR in set_T_nodes_from_profile: only implemented for n_order=3 (n_degrees=4).'
    stop
  end if

  do i = 1, node_list%n_nodes
    associate( v => node_list%node(i)%values, x => node_list%node(i)%x )
      ! --- The nodal degrees of freedom are (f, df/du, df/dv, d2f/dudv) with respect to the
      !     node's local coordinate directions (u,v); d2/du2 and d2/dv2 are not needed.
      call prescribed_T_eval(xpoint2, xcase2, Z_xpoint, psi_axis, psi_bnd,                       &
                             v(1,1,var_psi), v(1,2,var_psi), v(1,3,var_psi), 0.d0, v(1,4,var_psi), 0.d0, &
                             x(1,1,2),       x(1,2,2),       x(1,3,2),       0.d0, x(1,4,2),       0.d0, &
                             T, T_s, T_t, T_ss, T_st, T_tt)
      v(:,:,i_var) = 0.d0
      v(1,1,i_var) = T
      v(1,2,i_var) = T_s
      v(1,3,i_var) = T_t
      v(1,4,i_var) = T_st
    end associate
    node_list%node(i)%deltas(:,:,i_var) = 0.d0
  end do

end subroutine set_T_nodes_from_profile



end module mod_prescribed_T
