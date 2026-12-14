! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICENSE file
! distributed with this code, or at http://mpas-dev.github.com/license.html
!
!=================================================================================================================
 module mpas_atmphys_driver
 use mpas_kind_types
 use mpas_pool_routines

 use mpas_atmphys_driver_cloudiness
 use mpas_atmphys_driver_convection
 use mpas_atmphys_driver_gwdo
 use mpas_atmphys_driver_lsm
 use mpas_atmphys_driver_lsm_noahmp
 use mpas_atmphys_driver_pbl
 use mpas_atmphys_driver_radiation_lw
 use mpas_atmphys_driver_radiation_sw 
 use mpas_atmphys_driver_seaice,only: allocate_seaice,deallocate_seaice,driver_seaice
 use mpas_atmphys_driver_sfclayer
 use mpas_atmphys_driver_oml
 use mpas_atmphys_constants
 use mpas_atmphys_interface
 use mpas_atmphys_sfc_diagnostics,only: atmphys_sfc_diagnostics
 use mpas_atmphys_update
 use mpas_atmphys_vars, only: l_camlw,l_conv,l_radtlw,l_radtsw,kts,kte,dt_pbl
 use mpas_timer

 use module_pbl_scalars, only: driver_pbl_scalars

 implicit none
 private
 public:: physics_driver
 !
 ! Abstract interface for routine used to communicate halos of fields
 ! in a named group
 !
 abstract interface
      subroutine halo_exchange_routine(domain, halo_group, ierr)

         use mpas_derived_types, only : domain_type

         type (domain_type), intent(inout) :: domain
         character(len=*), intent(in) :: halo_group
         integer, intent(out), optional :: ierr

      end subroutine halo_exchange_routine
 end interface


!MPAS top physics driver.
!Laura D. Fowler (send comments to laura@ucar.edu).
!2013-05-01.
!
! subroutine physics_driver is the top physics driver from which separate drivers for all physics
! parameterizations, except cloud microphysics parameterizations are called.
!
! subroutines called in mpas_atmphys_driver:
! ------------------------------------------
! allocate_forall_physics     : allocate local arrays defining atmospheric soundings (pressure,..)
! allocate_cloudiness         : allocate all local arrays used in driver_cloudiness.
! allocate_convection         : allocate all local arrays used in driver_convection.
! allocate_gwdo               : allocate all local arrays used in driver_gwdo.
! allocate_lsm                : allocate all local arrays used in driver_lsm.
! allocate_pbl                : allocate all local arrays used in driver_pbl.
! allocate_radiation_lw       : allocate all local arrays used in driver_radiation_lw.
! allocate_radiation_sw       : allocate all local arrays used in driver_radiation_sw.
! allocate_sfclayer           : allocate all local arrays used in driver_sfclayer.
!
! deallocate_forall_physics   : deallocate local arrays defining atmospheric soundings.
! deallocate_cloudiness       : dedeallocate all local arrays used in driver_cloudiness.
! deallocate_convection       : deallocate all local arrays used in driver_convection.
! deallocate_gwdo             : deallocate all local arrays used in driver_gwdo.
! deallocate_lsm              : deallocate all local arrays used in driver_lsm.
! deallocate_pbl              : deallocate all local arrays used in driver_pbl.
! deallocate_radiation_lw     : deallocate all local arrays used in driver_radiation_lw.
! deallocate_radiation_sw     : deallocate all local arrays used in driver_radiation_sw.
! deallocate_sfclayer         : deallocate all local arrays used in driver_sfclayer.
!
! MPAS_to_physics             :
! driver_cloudiness           : driver for parameterization of fractional cloudiness.
! driver_convection           : driver for parameterization of convection.
! driver_gwdo                 : driver for parameterization of gravity wave drag over orography.
! driver_lsm                  : driver for land-surface scheme.
! driver_pbl                  : driver for planetary boundary layer scheme.
! driver_radiation_sw         : driver for short wave radiation schemes.
! driver_radiation_lw         : driver for long wave radiation schemes.
! driver_sfclayer             : driver for surface layer scheme.
! update_convection_step1     : updates lifetime of deep convective clouds in Kain-Fritsch scheme.
! update_convection_step2     : updates accumulated precipitation output from convection schemes.
! update_radiation_diagnostics: updates accumulated radiation diagnostics from radiation schemes.
! update_sfcflux_diagnostics  : updates accumulated surface flux diagnostics from LSM/Sfc layer schemes.
!
! add-ons and modifications to sourcecode:
! ----------------------------------------
! * removed call to calculate atmospheric soundings for the hydrostatic dynamical core.
!   Laura D. Fowler (2013-05-06).
! * removed the namelist option config_eddy_scheme and associated sourcecode.
! * removed the namelist option config_conv_shallow_scheme and associated sourcecode.
!   Laura D. Fowler (birch.ucar.edu) / 2013-05-29.
! * added block%atm_input in calls to subroutines driver_radiation_lw amd driver_radiation_lw.
!   Laura D. Fowler (laura@ucar.edu) / 2013-07-03.
! * modified sourcecode to use pools.
!   Laura D. Fowler (laura@ucar.edu) / 2014-05-15.
! * renamed config_conv_deep_scheme to config_convection_scheme.
!   Laura D. Fowler (laura@ucar.edu) / 2014-09-18.
! * in the call to driver_convection, added block%configs needed for the implementation of the
!   Grell-Freitas convection scheme.
!   Laura D. Fowler (laura@ucar.edu) / 2016-03-30.
! * modified the call to the subroutines driver_sfclayer and driver_pbl for the implementation
!   of the MYNN surface layer scheme and PBL schemes. itimestep and block%configs are added to
!   the argument list.
!   Laura D. Fowler (laura@ucar.edu) / 2015-01-06.
! * now only call subroutine update_convection_step2 when config_convection_scheme is not off.
!   Laura D. Fowler (laura@ucar.edu) / 2016-04-13.
! * modified call to driver_cloudiness to accomodate the calculation of the cloud fraction with the Thompson
!   cloud microphysics scheme.
!   Laura D. Fowler (laura@ucar.edu) / 2016-06-04.
! * added call to the Noah-MP land surface scheme.
!   Laura D. Fowler (laura@ucar.edu) / 2024-03-11.
! * Added call to boundary layer mixing for 'extras' scalars (see routine driver_pbl_scalars)
!   Saulo R. Freitas (saulo.freitas@inpe.br) / 2024-09-19


 contains


!=================================================================================================================
 subroutine physics_driver(domain,itimestep,xtime_s,exchange_halo_group)
!=================================================================================================================

!input arguments:
 integer,intent(in):: itimestep
 real(kind=RKIND),intent(in):: xtime_s
 
 procedure (halo_exchange_routine) :: exchange_halo_group

!inout arguments:
 type(domain_type),intent(inout):: domain

!local pointers:
 type(mpas_pool_type),pointer::  configs,             &
                                 mesh,                &
                                 state,               &
                                 diag,                &
                                 diag_physics,        &
                                 diag_physics_noahmp, &
                                 output_noahmp,       &
                                 tend_physics,        &
                                 atm_input,           &
                                 ngw_input,           &
                                 sfc_input

 logical,pointer:: config_frac_seaice

 character(len=StrKIND),pointer:: config_bucket_update,     &
                                  config_convection_scheme, &
                                  config_gwdo_scheme,       &
                                  config_lsm_scheme,        &
                                  config_pbl_scheme,        &
                                  config_radt_lw_scheme,    &
                                  config_radt_sw_scheme,    &
                                  config_sfclayer_scheme

 logical, pointer:: config_oml1d
 real(kind=RKIND),pointer:: config_bucket_radt
 real(kind=RKIND),pointer:: config_bucket_sflx

!local variables:
 type(block_type),pointer:: block

 logical, pointer :: use_shoc_shear
 integer, pointer :: nCellsSolve, nVertLevels
 real(kind=RKIND), allocatable :: grad_shoc(:,:,:)
 integer:: time_lev
 integer:: thread

 integer,pointer:: nThreads
 integer,dimension(:),pointer:: cellSolveThreadStart, cellSolveThreadEnd

!=================================================================================================================
!call mpas_log_write('')
!call mpas_log_write('--- enter subroutine mpas_atmphys_driver:')

 call mpas_timer_start('physics driver')

 call mpas_pool_get_config(domain%configs,'config_convection_scheme',config_convection_scheme)
 call mpas_pool_get_config(domain%configs,'config_gwdo_scheme'      ,config_gwdo_scheme      )
 call mpas_pool_get_config(domain%configs,'config_lsm_scheme'       ,config_lsm_scheme       )
 call mpas_pool_get_config(domain%configs,'config_pbl_scheme'       ,config_pbl_scheme       )
 call mpas_pool_get_config(domain%configs,'config_radt_lw_scheme'   ,config_radt_lw_scheme   )
 call mpas_pool_get_config(domain%configs,'config_radt_sw_scheme'   ,config_radt_sw_scheme   )
 call mpas_pool_get_config(domain%configs,'config_sfclayer_scheme'  ,config_sfclayer_scheme  )
 call mpas_pool_get_config(domain%configs,'config_bucket_radt'      ,config_bucket_radt      )
 call mpas_pool_get_config(domain%configs,'config_bucket_sflx'      ,config_bucket_sflx      )
 call mpas_pool_get_config(domain%configs,'config_bucket_update'    ,config_bucket_update    )
 call mpas_pool_get_config(domain%configs,'config_frac_seaice'      ,config_frac_seaice      ) 
 call mpas_pool_get_config(domain%configs,'config_oml1d'            ,config_oml1d            )

 if(config_convection_scheme .ne. 'off' .or. &
    config_lsm_scheme        .ne. 'off' .or. &
    config_pbl_scheme        .ne. 'off' .or. & 
    config_radt_lw_scheme    .ne. 'off' .or. &
    config_radt_sw_scheme    .ne. 'off' .or. &
    config_sfclayer_scheme   .ne. 'off') then

 call mpas_pool_get_config(domain%configs,'config_shocmf_3d_shear',use_shoc_shear)
 if (use_shoc_shear) call exchange_halo_group(domain,'physics:shoc_winds')

 block => domain % blocklist
 do while(associated(block))

    call mpas_pool_get_subpool(block%structs,'mesh'               ,mesh               )
    call mpas_pool_get_subpool(block%structs,'state'              ,state              )
    call mpas_pool_get_subpool(block%structs,'diag'               ,diag               )
    call mpas_pool_get_subpool(block%structs,'diag_physics'       ,diag_physics       )
    call mpas_pool_get_subpool(block%structs,'diag_physics_noahmp',diag_physics_noahmp)
    call mpas_pool_get_subpool(block%structs,'output_noahmp'      ,output_noahmp      )
    call mpas_pool_get_subpool(block%structs,'atm_input'          ,atm_input          )
    call mpas_pool_get_subpool(block%structs,'sfc_input'          ,sfc_input          )
    call mpas_pool_get_subpool(block%structs,'ngw_input'          ,ngw_input          )
    call mpas_pool_get_subpool(block%structs,'tend_physics'       ,tend_physics       )

    call mpas_pool_get_dimension(block%dimensions,'nThreads',nThreads)

    call mpas_pool_get_dimension(block%dimensions,'cellSolveThreadStart',cellSolveThreadStart)
    call mpas_pool_get_dimension(block%dimensions,'cellSolveThreadEnd',cellSolveThreadEnd)

    !allocate arrays shared by all physics parameterizations:
    call allocate_forall_physics(block%configs)

    !physics prep step:
    time_lev = 1

!$OMP PARALLEL DO
    do thread=1,nThreads
       call MPAS_to_physics(block%configs,mesh,state,time_lev,diag,diag_physics, &
                            cellSolveThreadStart(thread),cellSolveThreadEnd(thread))
    end do
!$OMP END PARALLEL DO

    !call to cloud scheme:
    if(l_radtlw .or. l_radtsw) then
       call allocate_cloudiness
!$OMP PARALLEL DO
       do thread=1,nThreads
          call driver_cloudiness(block%configs,mesh,diag_physics,sfc_input, &
                                 cellSolveThreadStart(thread),cellSolveThreadEnd(thread))
       end do
!$OMP END PARALLEL DO
    endif

    !call to short wave radiation scheme:
    if(l_radtsw) then
       time_lev = 1
       call allocate_radiation_sw(block%configs,xtime_s)
!$OMP PARALLEL DO
       do thread=1,nThreads
          call driver_radiation_sw(itimestep,block%configs,mesh,state,time_lev,diag_physics, &
                                   atm_input,sfc_input,tend_physics,xtime_s, &
                                   cellSolveThreadStart(thread),cellSolveThreadEnd(thread))
       end do
!$OMP END PARALLEL DO
    endif

    !call to long wave radiation scheme:
    if(l_radtlw) then
       time_lev = 1
       call allocate_radiation_lw(block%configs,xtime_s)
!$OMP PARALLEL DO
       do thread=1,nThreads
          call driver_radiation_lw(xtime_s,block%configs,mesh,state,time_lev,diag_physics, &
                                   atm_input,sfc_input,tend_physics, &
                                   cellSolveThreadStart(thread),cellSolveThreadEnd(thread))
       end do
!$OMP END PARALLEL DO
    endif

    !call to accumulate long- and short-wave diagnostics if needed:
     if(config_bucket_update /= 'none' .or. config_bucket_radt .gt. 0._RKIND) then
!$OMP PARALLEL DO
       do thread=1,nThreads
          call update_radiation_diagnostics(block%configs,mesh,diag_physics, &
                                            cellSolveThreadStart(thread),cellSolveThreadEnd(thread))
       end do
!$OMP END PARALLEL DO
     endif

    !deallocate all radiation arrays:
    if(config_radt_sw_scheme.ne.'off' .or. config_radt_lw_scheme.ne.'off') &
       call deallocate_cloudiness
    if(config_radt_sw_scheme.ne.'off') call deallocate_radiation_sw(block%configs)
    if(config_radt_lw_scheme.ne.'off') call deallocate_radiation_lw(block%configs)

    !call to surface-layer scheme:
    if(config_sfclayer_scheme .ne. 'off') then
       call allocate_sfclayer(block%configs)
!$OMP PARALLEL DO
       do thread=1,nThreads
          call driver_sfclayer(itimestep,block%configs,mesh,diag_physics,sfc_input, &
                               cellSolveThreadStart(thread),cellSolveThreadEnd(thread), &
                               state, time_lev)
       end do
!$OMP END PARALLEL DO
       call deallocate_sfclayer(block%configs)
    endif

    !call to 1d ocean mixed-layer model
    if(config_oml1d) call driver_oml1d(block%configs,mesh,diag,diag_physics,sfc_input)

    !call to land-surface scheme:
    if(config_lsm_scheme .ne. 'off') then
       if(config_lsm_scheme == 'sf_noah') then
          call allocate_lsm
!$OMP PARALLEL DO
          do thread=1,nThreads
             call driver_lsm(itimestep,block%configs,mesh,diag_physics,sfc_input, &
                             cellSolveThreadStart(thread),cellSolveThreadEnd(thread))
          end do
!$OMP END PARALLEL DO
       call deallocate_lsm

       elseif(config_lsm_scheme == 'sf_noahmp') then
          do thread=1,nThreads
             call driver_lsm_noahmp(block%configs,mesh,state,time_lev,diag,diag_physics,   &
                                    diag_physics_noahmp,output_noahmp,sfc_input,itimestep, &
                                    cellSolveThreadStart(thread),cellSolveThreadEnd(thread))
          enddo
       endif

       call allocate_seaice(block%configs)
!$OMP PARALLEL DO
       do thread=1,nThreads
          call driver_seaice(block%configs,diag_physics,sfc_input, &
                             cellSolveThreadStart(thread),cellSolveThreadEnd(thread))
       enddo
!$OMP END PARALLEL DO
       call deallocate_seaice(block%configs)

!$OMP PARALLEL DO
       do thread=1,nThreads
          call atmphys_sfc_diagnostics(block%configs,mesh,diag,diag_physics,sfc_input,output_noahmp, &
                           cellSolveThreadStart(thread),cellSolveThreadEnd(thread))
       enddo
!$OMP END PARALLEL DO
    endif


    !call to accumulate surface flux diagnostics if needed:
     if(config_bucket_update /= 'none' .or. config_bucket_sflx > 0._RKIND) then
!$OMP PARALLEL DO
       do thread=1,nThreads
          call update_sfcflux_diagnostics(block%configs,mesh,diag_physics, &
                                          cellSolveThreadStart(thread), cellSolveThreadEnd(thread))
       end do
!$OMP END PARALLEL DO
     endif


    !call to pbl schemes:
    if(config_pbl_scheme .ne. 'off' .and. config_sfclayer_scheme .ne. 'off') then
       call allocate_pbl(block%configs)
       if (use_shoc_shear) then
          call mpas_pool_get_dimension(mesh,'nCellsSolve',nCellsSolve)
          call mpas_pool_get_dimension(mesh,'nVertLevels',nVertLevels)
          allocate(grad_shoc(nCellsSolve,nVertLevels,6))
          call shoc_horizontal_gradients(mesh,state,diag,time_lev,grad_shoc)
          ! The SHOC adapter advances all owned columns in one call.
          call driver_pbl(itimestep,block%configs,mesh,sfc_input,diag_physics,tend_physics,1,nCellsSolve,grad_shoc)
          deallocate(grad_shoc)
       end if
!$OMP PARALLEL DO
       do thread=1,nThreads
          if (.not. use_shoc_shear) call driver_pbl(itimestep,block%configs,mesh,sfc_input,diag_physics,tend_physics, &
                          cellSolveThreadStart(thread),cellSolveThreadEnd(thread))

          call driver_pbl_scalars(itimestep,diag_physics,block%configs,state,mesh,time_lev, &
                                  cellSolveThreadStart(thread),cellSolveThreadEnd(thread),kts,kte,dt_pbl)
       end do
!$OMP END PARALLEL DO
       call deallocate_pbl(block%configs)

    endif

    !call to gravity wave drag over orography scheme:
    if(config_gwdo_scheme .ne. 'off') then
       call allocate_gwdo(block%configs)
!$OMP PARALLEL DO
       do thread=1,nThreads
          call driver_gwdo(itimestep,block%configs,mesh,sfc_input,ngw_input,diag_physics,       &
                           tend_physics,cellSolveThreadStart(thread),cellSolveThreadEnd(thread))
       end do
!$OMP END PARALLEL DO
       call deallocate_gwdo(block%configs)
    endif

    !call to convection scheme:
!$OMP PARALLEL DO
    do thread=1,nThreads
       call update_convection_step1(block%configs,diag_physics,tend_physics, &
                            cellSolveThreadStart(thread),cellSolveThreadEnd(thread))
    end do
!$OMP END PARALLEL DO
    if(l_conv) then
       call allocate_convection(block%configs)
!$OMP PARALLEL DO
       do thread=1,nThreads
          call driver_convection(itimestep,block%configs,mesh,sfc_input,diag_physics,tend_physics,diag,domain%dminfo, &
                                 cellSolveThreadStart(thread), cellSolveThreadEnd(thread),exchange_halo_group,block,state,time_lev)
       end do
!$OMP END PARALLEL DO
       call deallocate_convection(block%configs)
    endif
    !update diagnostics:
    if(config_convection_scheme .ne. 'off') then
!$OMP PARALLEL DO
       do thread=1,nThreads
          call update_convection_step2(block%configs,mesh,sfc_input,diag_physics,tend_physics,state,diag, &
                                       time_lev,cellSolveThreadStart(thread),cellSolveThreadEnd(thread),  &
                                       exchange_halo_group,block)
       end do
!$OMP END PARALLEL DO
    end if

    !deallocate arrays shared by all physics parameterizations:
    call deallocate_forall_physics(block%configs)

    block => block % next
 end do 

 ! All blocks have finished SHOC. Refresh the coefficient once for dynamics.
 if (use_shoc_shear) call exchange_halo_group(domain,'physics:km_shoc_horiz')

 endif

 call mpas_timer_stop('physics driver')

!call mpas_log_write('--- enter subroutine mpas_atmphys_driver:')
!call mpas_log_write('')

 end subroutine physics_driver

!=================================================================================================================
 ! Compute horizontal derivatives on a fixed model level, before column physics.
 ! A future constant-height operator would also account for the slope of that level.
 subroutine shoc_horizontal_gradients(mesh,state,diag,time_lev,grad)
 type(mpas_pool_type), intent(in) :: mesh,state,diag
 integer, intent(in) :: time_lev
 real(kind=RKIND), intent(out) :: grad(:,:,:)
 integer, pointer :: nCells, nEdgesOnCell(:), edgesOnCell(:,:), cellsOnEdge(:,:)
 real(kind=RKIND), pointer :: u(:,:), v(:,:), w(:,:), defc_a(:,:), defc_b(:,:), coef_x(:,:), coef_y(:,:)
 integer :: c, nlev

 call mpas_pool_get_dimension(mesh,'nCells',nCells)
 call mpas_pool_get_array(mesh,'nEdgesOnCell',nEdgesOnCell)
 call mpas_pool_get_array(mesh,'edgesOnCell',edgesOnCell)
 call mpas_pool_get_array(mesh,'cellsOnEdge',cellsOnEdge)
 call mpas_pool_get_array(mesh,'defc_a',defc_a)
 call mpas_pool_get_array(mesh,'defc_b',defc_b)
 call mpas_pool_get_array(mesh,'cell_gradient_coef_x',coef_x)
 call mpas_pool_get_array(mesh,'cell_gradient_coef_y',coef_y)
 call mpas_pool_get_array(state,'u',u,time_lev)
 call mpas_pool_get_array(state,'w',w,time_lev)
 call mpas_pool_get_array(diag,'v',v)

 ! The MPAS padding column at nCells+1 comes immediately after the last halo cell.
 ! The outer regional row has zero weights, but the face average still reads w
 ! at both cell indices on every edge, so keep the padding value finite.
 w(:,nCells+1) = 0.0_RKIND
 nlev = size(grad,2)
 !$omp parallel do
 do c = 1,size(grad,1)
    call cell_gradients(c)
 end do
 !$omp end parallel do

 contains

 recursive subroutine cell_gradients(c)
 integer, intent(in) :: c
 integer :: j,e,c1,c2,k,ks
 real(kind=RKIND) :: a,b,g,cc,ss,cs,w_face,un,ut
 real(kind=RKIND) :: dwdx(nlev+1),dwdy(nlev+1)
 grad(c,:,:) = 0.0_RKIND
 dwdx = 0.0_RKIND
 dwdy = 0.0_RKIND
 do j = 1,nEdgesOnCell(c)
    e = edgesOnCell(j,c)
    c1 = cellsOnEdge(1,e)
    c2 = cellsOnEdge(2,e)
    a = defc_a(j,c)
    b = defc_b(j,c)
    g = sqrt(a*a+b*b)
    ! The square root gives only the magnitude of g. Restore the MPAS edge sign
    ! (negative for the second cell in cellsOnEdge) before reconstructing cc and ss.
    ! Ref: https://github.com/MPAS-Dev/MPAS-Model/blob/c0f839d525eaecf8be7ed59cd7f20bf98e716637/src/core_atmosphere/mpas_atm_core.F#L1838
    if (c1 /= c) g = -g
    cc = 0.5_RKIND*(g+a)
    ss = 0.5_RKIND*(g-a)
    cs = 0.5_RKIND*b
    do k = 1,nlev
       ! MPAS mass levels run from k=1 near the surface to k=nlev at the top.
       ! Store all six gradients in SHOC order: ks=1 at the top, ks=nlev near the surface.
       ks = nlev+1-k
       un = u(k,e)
       ut = v(k,e)
       grad(c,ks,1) = grad(c,ks,1) + cc*un - cs*ut
       grad(c,ks,2) = grad(c,ks,2) + cs*un - ss*ut
       grad(c,ks,3) = grad(c,ks,3) + cs*un + cc*ut
       grad(c,ks,4) = grad(c,ks,4) + ss*un + cs*ut
    end do
    do k = 1,nlev+1
       w_face = 0.5_RKIND*(w(k,c1)+w(k,c2))
       dwdx(k) = dwdx(k) + coef_x(j,c)*w_face
       dwdy(k) = dwdy(k) + coef_y(j,c)*w_face
    end do
 end do
 ! MPAS_to_physics defines zmid_p halfway between the interfaces.
 do k = 1,nlev
    ks = nlev+1-k
    grad(c,ks,5) = 0.5_RKIND*(dwdx(k)+dwdx(k+1))
    grad(c,ks,6) = 0.5_RKIND*(dwdy(k)+dwdy(k+1))
 end do
 end subroutine cell_gradients
 end subroutine shoc_horizontal_gradients

 end module mpas_atmphys_driver
!=================================================================================================================
