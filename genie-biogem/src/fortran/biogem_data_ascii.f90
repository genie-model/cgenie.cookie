! ******************************************************************************************************************************** !
! biogem_data_ascii.f90
! BioGeM
! DATA LOADING/SAVING ROUTINES -- ASCII OUTPUT
! ******************************************************************************************************************************** !


MODULE biogem_data_ascii


  USE biogem_lib
  USE biogem_box
  IMPLICIT NONE
  SAVE


CONTAINS


  ! ****************************************************************************************************************************** !
  ! INITIALIZE DATA SAVING
  SUBROUTINE sub_init_data_save_runtime()
    USE genie_util, ONLY:check_unit,check_iostat
    ! ---------------------------------------------------------------- !
    ! DEFINE LOCAL VARIABLES
    ! ---------------------------------------------------------------- !
    ! local variables
    INTEGER::l,io,ia,is,ic,ios,idm2D
    integer::ib,id
    CHARACTER(len=255)::loc_filename
    CHARACTER(len=255)::loc_string,loc_string_title,loc_string_units,loc_string_header
    CHARACTER(len=16)::loc_string_Daby,loc_string_Dshf
    real::loc_t = 0.0
    logical::loc_save
    ! ---------------------------------------------------------------- !
    ! INITIALIZE LOCAL VARIABLES
    ! ---------------------------------------------------------------- !
    ! convert abyssal cut-off depth value and form string
    loc_string_Daby = '(>'// fun_conv_num_char_n(4,int(par_data_save_aby_Dmin)) //'m)'
    loc_string_Dshf = '(<'// fun_conv_num_char_n(4,int(par_data_save_aby_Dmin)) //'m)'
    ! ---------------------------------------------------------------- !
    ! CLIMATE
    ! ---------------------------------------------------------------- !
    if (ctrl_save_hidden_climate) then
       ! atmosphere
       loc_filename = fun_data_timeseries_filename(loc_t,par_outdir_name,'timeseries','climate_SAT',string_results_ext)
       loc_string = '% time (yr) / global mean surface air temperature (degrees C)'
       OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
       write(unit=out,fmt=*,iostat=ios) trim(loc_string)
       CLOSE(unit=out,iostat=ios)
       loc_filename = fun_data_timeseries_filename(loc_t,par_outdir_name,'timeseries','climate_humidity',string_results_ext)
       loc_string = '% time (yr) / global mean surface humidity ( )'
       OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
       write(unit=out,fmt=*,iostat=ios) trim(loc_string)
       CLOSE(unit=out,iostat=ios)
       ! ocean surface
       loc_filename = fun_data_timeseries_filename(loc_t,par_outdir_name,'timeseries','climate_SST',string_results_ext)
       loc_string = '% time (yr) / global mean sea surface temperature (degrees C)'
       OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
       write(unit=out,fmt=*,iostat=ios) trim(loc_string)
       CLOSE(unit=out,iostat=ios)
       loc_filename = fun_data_timeseries_filename(loc_t,par_outdir_name,'timeseries','climate_SSS',string_results_ext)
       loc_string = '% time (yr) / global mean sea surface salinity (PSU)'
       OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
       write(unit=out,fmt=*,iostat=ios) trim(loc_string)
       CLOSE(unit=out,iostat=ios)
    end if
    ! ---------------------------------------------------------------- !
    ! misc climate
    ! ---------------------------------------------------------------- !
    IF (ctrl_save_hidden_climate) THEN
       ! ------------------------------------------------------------- ! seaice
       loc_filename=fun_data_timeseries_filename( &
            & loc_t,par_outdir_name,'timeseries','climate_seaice',string_results_ext)
       if (ctrl_save_hidden_extra) then
          loc_string = '% time (yr) / global sea-ice area (m2) / mean sea-ice cover (%) / '// &
               & 'global sea-ice volume (m3) / mean sea-ice thickness (m)'
       else
          loc_string = '% time (yr) / global mean sea-ice cover (%)'
       end if
       call check_unit(out,__LINE__,__FILE__)
       OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
       call check_iostat(ios,__LINE__,__FILE__)
       write(unit=out,fmt=*,iostat=ios) trim(loc_string)
       call check_iostat(ios,__LINE__,__FILE__)
       CLOSE(unit=out,iostat=ios)
       call check_iostat(ios,__LINE__,__FILE__)
       ! ------------------------------------------------------------- ! OPSI
       loc_filename=fun_data_timeseries_filename( &
            & loc_t,par_outdir_name,'timeseries','climate_opsi',string_results_ext)
       if (goldstein_jsf < n_j) then
          loc_string = '% time (yr) ; '// &
               & 'global min opsi (Sv) [depth > '// fun_conv_num_char_n(4,int(par_data_save_opsi_Dmin)) //' m] ; '// &
               & 'global max opsi (Sv) [depth > '// fun_conv_num_char_n(4,int(par_data_save_opsi_Dmin)) //' m] ; '// &
               & 'Atlantic min opsi (Sv) [depth > '// fun_conv_num_char_n(4,int(par_data_save_opsi_Dmin)) //' m] ; '// &
               & 'Atlantic max opsi (Sv) [depth > '// fun_conv_num_char_n(4,int(par_data_save_opsi_Dmin)) //' m]'
       else
          loc_string = '% time (yr) ; '// &
               & 'global min opsi (Sv) [> '// fun_conv_num_char_n(4,int(par_data_save_opsi_Dmin)) //' m] ; '// &
               & 'global max opsi (Sv) [> '// fun_conv_num_char_n(4,int(par_data_save_opsi_Dmin)) //' m]'
       end if
       call check_unit(out,__LINE__,__FILE__)
       OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
       call check_iostat(ios,__LINE__,__FILE__)
       write(unit=out,fmt=*,iostat=ios) trim(loc_string)
       call check_iostat(ios,__LINE__,__FILE__)
       CLOSE(unit=out,iostat=ios)
       call check_iostat(ios,__LINE__,__FILE__)
       ! ------------------------------------------------------------- ! surface land (air) temperature SLT
       loc_filename=fun_data_timeseries_filename( &
            & loc_t,par_outdir_name,'timeseries','climate_SLT',string_results_ext)
       loc_string = '% time (yr) / mean (land) surface air temperature (degrees C)'
       call check_unit(out,__LINE__,__FILE__)
       OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
       call check_iostat(ios,__LINE__,__FILE__)
       write(unit=out,fmt=*,iostat=ios) trim(loc_string)
       call check_iostat(ios,__LINE__,__FILE__)
       CLOSE(unit=out,iostat=ios)
       call check_iostat(ios,__LINE__,__FILE__)
       ! ------------------------------------------------------------- ! insolation
       loc_filename=fun_data_timeseries_filename( &
            & loc_t,par_outdir_name,'timeseries','climate_insol',string_results_ext)
       loc_string = '% time (yr) / mean insolation (W m-2) / ' // &
            & 'N mean zonal insolation (W m-2) @ j=' // fun_conv_num_char_n(2,par_sig_j_N) // &
            & ' and BIOGEM time-step: ' // fun_conv_num_char_n(2,par_t_sig_count_N) // &
            & ' / ' // &
            & 'S mean zonal insolation (W m-2) @ j=' // fun_conv_num_char_n(2,par_sig_j_S) // &
            & ' and BIOGEM time-step: ' // fun_conv_num_char_n(2,par_t_sig_count_S)
       call check_unit(out,__LINE__,__FILE__)
       OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
       call check_iostat(ios,__LINE__,__FILE__)
       write(unit=out,fmt=*,iostat=ios) trim(loc_string)
       call check_iostat(ios,__LINE__,__FILE__)
       CLOSE(unit=out,iostat=ios)
       call check_iostat(ios,__LINE__,__FILE__)
       ! ------------------------------------------------------------- ! insolation (SWFLUX)
       loc_filename=fun_data_timeseries_filename( &
            & loc_t,par_outdir_name,'timeseries','climate_swflux',string_results_ext)
       loc_string = '% time (yr) / mean annual SW flux at surface (W m-2)'
       call check_unit(out,__LINE__,__FILE__)
       OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
       call check_iostat(ios,__LINE__,__FILE__)
       write(unit=out,fmt=*,iostat=ios) trim(loc_string)
       call check_iostat(ios,__LINE__,__FILE__)
       CLOSE(unit=out,iostat=ios)
       call check_iostat(ios,__LINE__,__FILE__)
       ! ---------------------------------------------------------------- ! age tracers
       IF (ctrl_force_ocn_age) THEN
          loc_filename=fun_data_timeseries_filename(loc_t, &
               & par_outdir_name,'timeseries','climate_ventilation_age',string_results_ext)
          loc_string_title = '% idealized ventilation age'
          loc_string_units = '% units: years'
          ! set header string
          if (par_data_save_aby_Dmin > const_real_nullsmall) then
             if (ctrl_save_hidden_extra) then
                loc_string = '% time (yr) / '// &
                     & 'mean global ocean / '// &
                     & 'mean global surface  / '// &
                     & 'mean global seafloor / '// &
                     & 'mean abyssal seafloor '//TRIM(loc_string_Daby)//' / '// &
                     & 'mean shallow seafloor '//TRIM(loc_string_Dshf)
             else
                loc_string = '% time (yr) / '// &
                     & 'mean global seafloor / '// &
                     & 'mean abyssal seafloor '//TRIM(loc_string_Daby)//' / '// &
                     & 'mean shelfal seafloor '//TRIM(loc_string_Dshf)
             end if
          else
             loc_string = '% time (yr) / '// &
                  & 'mean global seafloor ventilation age (yr)'
          end if
          ! print to file
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          write(unit=out,fmt=*,iostat=ios) trim(loc_string)
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
       end if
    end if
    ! ---------------------------------------------------------------- !
    ! ATMOSPHERE TRACERS
    ! ---------------------------------------------------------------- !
    ! NOTE: hide (as 'extra' output) atmospheric temp and humidity becasue they are already saved as 'climate' variables
    IF (ctrl_save_basic_reservoirs) THEN
       DO l=1,n_l_atm
          ia = conv_iselected_ia(l)
          loc_filename=fun_data_timeseries_filename( &
               & loc_t,par_outdir_name,'timeseries','atm_'//TRIM(string_atm(ia)),string_results_ext &
               & )
          loc_string_title = '% evolution of atmospheric tracer: '//TRIM(string_atm(ia))
          loc_string_units = '% units: degrees C (temperature), ??? (humidity), &
               & atm (gas partial pressure) or mol (inventories), o/oo (isotopes)'
          ! set header string
          SELECT CASE (atm_type(ia))
          CASE (0)
             loc_string_header =  '% time (yr) / ' // &
                  & 'global surface mean'
          case default
             if (ctrl_save_hidden_extra) then
                loc_string_header =  '% time (yr) / ' // &
                     & 'global inventory / ' // &
                     & 'global surface mean'
             else
                loc_string_header =  '% time (yr) / ' // &
                     & 'global surface mean'
             end if
          end select
          ! print to file
          SELECT CASE (atm_type(ia))
          case (n_itype_min:n_itype_max)
             IF (ctrl_save_basic_proxies) THEN
                call check_unit(out,__LINE__,__FILE__)
                OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
                write(unit=out,fmt=*,iostat=ios) trim(loc_string_title)
                write(unit=out,fmt=*,iostat=ios) trim(loc_string_units)
                write(unit=out,fmt=*,iostat=ios) trim(loc_string_header)
                call check_iostat(ios,__LINE__,__FILE__)
                CLOSE(unit=out,iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
             end if
          case default
             call check_unit(out,__LINE__,__FILE__)
             OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             write(unit=out,fmt=*,iostat=ios) trim(loc_string_title)
             write(unit=out,fmt=*,iostat=ios) trim(loc_string_units)
             write(unit=out,fmt=*,iostat=ios) trim(loc_string_header)
             call check_iostat(ios,__LINE__,__FILE__)
             CLOSE(unit=out,iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
          end SELECT
       END DO
    END IF
    ! ---------------------------------------------------------------- !
    ! OCEAN TRACERS
    ! ---------------------------------------------------------------- !
    IF (ctrl_save_basic_reservoirs) THEN
       DO l=1,n_l_ocn
          io = conv_iselected_io(l)
          loc_filename=fun_data_timeseries_filename( &
               & loc_t,par_outdir_name,'timeseries','ocn_'//TRIM(string_ocn(io)),string_results_ext &
               & )
          loc_string_title = '% evolution of ocean tracer: '//TRIM(string_ocn(io))
          loc_string_units = '% units: degrees C (temperature), PSU (salinty), &
               & mol kg-1 (tracer concentrations) or mol (inventories), o/oo (isotopes)'
          ! set header string
          SELECT CASE (ocn_type(io))
          CASE (0)
             if (par_data_save_aby_Dmin > const_real_nullsmall) then
                if (ctrl_save_hidden_extra) then
                   loc_string_header =  '% time (yr) / ' // &
                        & 'global mean / ' // &
                        & 'mean global surface / ' // &
                        & 'mean global surface (ice-free) / '// &
                        & 'mean global seafloor / '// &
                        & 'mean abyssal seafloor '//TRIM(loc_string_Daby)//' / '// &
                        & 'mean shelf seafloor '//TRIM(loc_string_Dshf)
                else
                   loc_string_header =  '% time (yr) / ' // &
                        & 'global mean / ' // &
                        & 'mean global surface / ' // &
                        & 'mean global seafloor / '// &
                        & 'mean abyssal seafloor '//TRIM(loc_string_Daby)//' / '// &
                        & 'mean shelf seafloor '//TRIM(loc_string_Dshf)
                end if
             else
                loc_string_header =  '% time (yr) / ' // &
                     & 'global mean / ' // &
                     & 'mean global surface / ' // &
                     & 'mean global seafloor'
             end if
          case default
             if (par_data_save_aby_Dmin > const_real_nullsmall) then
                if (ctrl_save_hidden_extra) then
                   loc_string_header =  '% time (yr) / ' // &
                        & 'global inventory / ' // &
                        & 'global mean / ' // &
                        & 'mean global surface / ' // &
                        & 'mean global surface (ice-free) / '// &
                        & 'mean global seafloor / '// &
                        & 'mean abyssal seafloor '//TRIM(loc_string_Daby)//' / '// &
                        & 'mean shelf seafloor '//TRIM(loc_string_Dshf)
                else
                   loc_string_header =  '% time (yr) / ' // &
                        & 'global mean / ' // &
                        & 'mean global surface / ' // &
                        & 'mean global seafloor / '// &
                        & 'mean abyssal seafloor '//TRIM(loc_string_Daby)//' / '// &
                        & 'mean shelf seafloor '//TRIM(loc_string_Dshf)
                end if
             else
                loc_string_header =  '% time (yr) / ' // &
                     & 'global inventory / ' // &
                     & 'global mean / ' // &
                     & 'mean global surface / ' // &
                     & 'mean global seafloor'
             end if
          end SELECT
          ! print to file
          SELECT CASE (ocn_type(io))
          case (n_itype_min:n_itype_max)
             IF (ctrl_save_basic_proxies) THEN
                call check_unit(out,__LINE__,__FILE__)
                OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
                write(unit=out,fmt=*,iostat=ios) trim(loc_string_title)
                write(unit=out,fmt=*,iostat=ios) trim(loc_string_units)
                write(unit=out,fmt=*,iostat=ios) trim(loc_string_header)
                call check_iostat(ios,__LINE__,__FILE__)
                CLOSE(unit=out,iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
             end if
          case default
             call check_unit(out,__LINE__,__FILE__)
             OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             write(unit=out,fmt=*,iostat=ios) trim(loc_string_title)
             write(unit=out,fmt=*,iostat=ios) trim(loc_string_units)
             write(unit=out,fmt=*,iostat=ios) trim(loc_string_header)
             call check_iostat(ios,__LINE__,__FILE__)
             CLOSE(unit=out,iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
          end SELECT
       END DO
    END IF
    ! ---------------------------------------------------------------- !
    ! core-top sediment composition
    ! ---------------------------------------------------------------- !
    IF (flag_sedgem .AND. ctrl_save_basic_reservoirs) THEN
       DO l=1,n_l_sed
          is = conv_iselected_is(l)
          loc_filename=fun_data_timeseries_filename( &
               & loc_t,par_outdir_name,'timeseries','sed_'//TRIM(string_sed(is)),string_results_ext &
               & )
          loc_string_title = '% evolution of surface sediment composition tracer: '//TRIM(string_sed(is))
          loc_string_units = '% units: wt% (bulk composition), years (age), o/oo (isotopes)'
          ! set header string
          if (par_data_save_aby_Dmin > const_real_nullsmall) then
             loc_string_header = '% time (yr) / ' // &
                  & 'mean global seafloor / '// &
                  & 'mean abyssal seafloor '//TRIM(loc_string_Daby)//' / '// &
                  & 'mean shelf seafloor '//TRIM(loc_string_Dshf)
          else
             loc_string_header = '% time (yr) / ' // &
                  & 'mean global seafloor'
          end if
          ! print to file
          SELECT CASE (sed_type(is))
          case (n_itype_min:n_itype_max)
             IF (ctrl_save_basic_proxies) THEN
                call check_unit(out,__LINE__,__FILE__)
                OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
                write(unit=out,fmt=*,iostat=ios) trim(loc_string_title)
                write(unit=out,fmt=*,iostat=ios) trim(loc_string_units)
                write(unit=out,fmt=*,iostat=ios) trim(loc_string_header)
                call check_iostat(ios,__LINE__,__FILE__)
                CLOSE(unit=out,iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
             end if
          case default
             call check_unit(out,__LINE__,__FILE__)
             OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             write(unit=out,fmt=*,iostat=ios) trim(loc_string_title)
             write(unit=out,fmt=*,iostat=ios) trim(loc_string_units)
             write(unit=out,fmt=*,iostat=ios) trim(loc_string_header)
             call check_iostat(ios,__LINE__,__FILE__)
             CLOSE(unit=out,iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
          end SELECT
       END DO
    END IF
    ! ---------------------------------------------------------------- !
    ! ocean carbonate chemistry
    ! ---------------------------------------------------------------- !
    IF (ctrl_save_basic_geochemistry) THEN
       if (ocn_select(io_DIC) .AND. ocn_select(io_ALK)) then
          DO ic=1,n_carb
             loc_filename=fun_data_timeseries_filename( &
                  & loc_t,par_outdir_name,'timeseries','carbchem_'//TRIM(string_carb(ic)),string_results_ext &
                  & )
             loc_string_title = '% carbonate chemistry properties (and isotopic composition, where relevant): '// &
                  & string_longname_carb(ic)
             loc_string_units = '% units: mol kg-1 (concentration), o/oo (isotope), atm (fugacity), or N/A (saturation)'
             ! set header string
             SELECT CASE (ic)
             CASE (ic_ohm_cal,ic_ohm_arg,ic_pHsws)
                if (par_data_save_aby_Dmin > const_real_nullsmall) then
                   if (ctrl_save_hidden_extra) then
                      loc_string_header = '% time (yr) / ' //&
                           & 'mean global surface (ice-free) / ' //&
                           & 'mean global surface (total area)'
!!$                      loc_string_header = '% time (yr) / ' //&
!!$                           & 'mean global surface (ice-free) / ' //&
!!$                           & 'mean global surface (total area) / ' //&
!!$                           & 'mean global seafloor / ' //&
!!$                           & 'mean abyssal seafloor '//TRIM(loc_string_Daby)//' / '// &
!!$                           & 'mean shelfal seafloor '//TRIM(loc_string_Dshf)
                   else
                      loc_string_header = '% time (yr) / ' //&
                           & 'mean global surface'
!!$                      loc_string_header = '% time (yr) / ' //&
!!$                           & 'mean global surface / ' //&
!!$                           & 'mean global seafloor / ' //&
!!$                           & 'mean abyssal seafloor '//TRIM(loc_string_Daby)//' / '// &
!!$                           & 'mean shelfal seafloor '//TRIM(loc_string_Dshf)
                   end if
                else
                   loc_string_header = '% time (yr) / ' //&
                        & 'mean global surface / ' //&
                        & 'mean global seafloor'
                end if
             CASE (ic_conc_CO2,ic_conc_HCO3,ic_conc_CO3)
                if (ctrl_save_basic_proxies .AND. ocn_select(io_DIC_13C)) then
                   loc_string_header = '% time (yr) / ' //&
                        & 'mean global surface / ' //&
                        & 'mean global surface d13C'
                else
                   loc_string_header = '% time (yr) / ' //&
                        & 'mean global surface'
                end if
             CASE (ic_fug_CO2,ic_RF0)
                if (ctrl_save_hidden_extra) then
                   loc_string_header = '% time (yr) / ' //&
                        & 'mean global surface (ice-free) / ' //&
                        & 'mean global surface (total area)'
                else
                   loc_string_header = '% time (yr) / ' //&
                        & 'mean global surface'
                end if
             case default
                loc_string_header = '% time (yr) / ' //&
                     & 'mean global surface'
             end SELECT
             ! print to file
             IF (ctrl_save_advanced_geochemistry) THEN
                call check_unit(out,__LINE__,__FILE__)
                OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
                write(unit=out,fmt=*,iostat=ios) trim(loc_string_title)
                write(unit=out,fmt=*,iostat=ios) trim(loc_string_units)
                write(unit=out,fmt=*,iostat=ios) trim(loc_string_header)
                call check_iostat(ios,__LINE__,__FILE__)
                CLOSE(unit=out,iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
             else
                SELECT CASE (ic)
                CASE (ic_pHsws,ic_conc_CO2,ic_conc_CO3,ic_conc_HCO3,ic_ohm_cal,ic_ohm_arg,ic_RF0)
                   call check_unit(out,__LINE__,__FILE__)
                   OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
                   call check_iostat(ios,__LINE__,__FILE__)
                   write(unit=out,fmt=*,iostat=ios) trim(loc_string_title)
                   write(unit=out,fmt=*,iostat=ios) trim(loc_string_units)
                   write(unit=out,fmt=*,iostat=ios) trim(loc_string_header)
                   call check_iostat(ios,__LINE__,__FILE__)
                   CLOSE(unit=out,iostat=ios)
                   call check_iostat(ios,__LINE__,__FILE__)
                end SELECT
             end if
          END DO
       end if
    end if
    ! ---------------------------------------------------------------- ! 
    ! Fe diagnostics
    ! ---------------------------------------------------------------- !
    IF (ctrl_save_basic_geochemistry) THEN
       IF (ocn_select(io_Fe) .OR. ocn_select(io_TDFe)) THEN
          ! total Fe inventory
          loc_filename=fun_data_timeseries_filename( &
               & loc_t,par_outdir_name,'timeseries','iron_Fe_tot',string_results_ext)
          loc_string = '% time (yr) / ' //&
               & 'global total ' // 'Fe' //' (mol) / ' //&
               & 'global mean ' // 'Fe' //' (mol kg-1) / ' //&
               & 'surface (ice-free) ' // 'Fe' //' (mol kg-1) / ' //&
               & 'benthic' //TRIM(loc_string_Daby)// 'Fe' //' (mol kg-1) / ' //&
               & 'surface ' // 'Fe' //' (mol kg-1)'
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          write(unit=out,fmt=*,iostat=ios) trim(loc_string)
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          ! aeolian diagnostics
          loc_filename=fun_data_timeseries_filename( &
               & loc_t,par_outdir_name,'timeseries','iron_det_Fe_tot',string_results_ext)
          loc_string = '% time (yr) / total aeolian Fe input (mol yr-1)'
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          write(unit=out,fmt=*,iostat=ios) trim(loc_string)
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          loc_filename=fun_data_timeseries_filename( &
               & loc_t,par_outdir_name,'timeseries','iron_det_Fe_dis',string_results_ext)
          loc_string = '% time (yr) / dissolved aeolian Fe input (mol yr-1)'
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          write(unit=out,fmt=*,iostat=ios) trim(loc_string)
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          loc_filename=fun_data_timeseries_filename( &
               & loc_t,par_outdir_name,'timeseries','iron_det_Fe_sol',string_results_ext)
          loc_string = '% time (yr) / mean aeolian Fe solubility (%)'
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          write(unit=out,fmt=*,iostat=ios) trim(loc_string)
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
       end IF
    end if
    ! ---------------------------------------------------------------- ! 
    ! export flux
    ! ---------------------------------------------------------------- !
    IF (ctrl_save_basic_biologicalpump) THEN
       DO l=1,n_l_sed
          is = conv_iselected_is(l)
          loc_filename=fun_data_timeseries_filename( &
               & loc_t,par_outdir_name,'timeseries','biop_fexport_'//TRIM(string_sed(is)),string_results_ext &
               & )
          SELECT CASE (sed_type(is))
          CASE (par_sed_type_bio,par_sed_type_abio, &
               & par_sed_type_POM,par_sed_type_CaCO3,par_sed_type_opal,par_sed_type_det, &
               & par_sed_type_scavenged)
             loc_string = '% time (yr) / global '//TRIM(string_sed(is))//' flux (mol yr-1) / global '// &
                  & TRIM(string_sed(is))//' density (mol m-2 yr-1) / global ' // TRIM(string_sed(is)) // ' DOM fraction'
          CASE (par_sed_type_age)
             loc_string = '% time (yr) / CaCO3 age (yr)'
          CASE (n_itype_min:n_itype_max)
             loc_string = '% time (yr) / global '//TRIM(string_sed(is))//' flux (mol yr-1) / global '// &
                  & TRIM(string_sed(is))//' delta (o/oo)'
          end SELECT
          SELECT CASE (sed_type(is))
          CASE (par_sed_type_bio,par_sed_type_abio, &
               & par_sed_type_POM,par_sed_type_CaCO3,par_sed_type_opal,par_sed_type_det, &
               & par_sed_type_scavenged,par_sed_type_age)
             call check_unit(out,__LINE__,__FILE__)
             OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             write(unit=out,fmt=*,iostat=ios) trim(loc_string)
             call check_iostat(ios,__LINE__,__FILE__)
             CLOSE(unit=out,iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
          CASE (n_itype_min:n_itype_max)
             IF (ctrl_save_basic_proxies) THEN
                call check_unit(out,__LINE__,__FILE__)
                OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
                write(unit=out,fmt=*,iostat=ios) trim(loc_string)
                call check_iostat(ios,__LINE__,__FILE__)
                CLOSE(unit=out,iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
             end if
          end SELECT
       END DO
    end if
    ! ---------------------------------------------------------------- !
    ! export rain ratios
    ! ---------------------------------------------------------------- !
    IF (ctrl_save_basic_biologicalpump) THEN
       if (sed_select(is_POC) .AND. sed_select(is_CaCO3)) then
          loc_filename=fun_data_timeseries_filename( &
               & loc_t,par_outdir_name,'timeseries','biop_fexportratio_CaCO32POC',string_results_ext)
          loc_string = '% time (yr) / CaCO3/POC ratio / POC/CaCO3 ratio'
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          write(unit=out,fmt=*,iostat=ios) trim(loc_string)
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
       end if
       if (sed_select(is_POC) .AND. sed_select(is_opal)) then
          loc_filename=fun_data_timeseries_filename( &
               & loc_t,par_outdir_name,'timeseries','biop_fexportratio_opal2POC',string_results_ext)
          loc_string = '% time (yr) / opal/POC ratio / POC/opal ratio'
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          write(unit=out,fmt=*,iostat=ios) trim(loc_string)
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
       end if
       if (sed_select(is_POC) .AND. sed_select(is_POP)) then
          loc_filename=fun_data_timeseries_filename( &
               & loc_t,par_outdir_name,'timeseries','biop_fexportratio_POP2POC',string_results_ext)
          loc_string = '% time (yr) / POP/POC ratio (o/oo) / POC/POP ratio'
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          write(unit=out,fmt=*,iostat=ios) trim(loc_string)
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
       end if
       if (sed_select(is_POC) .AND. sed_select(is_POFe)) then
          loc_filename=fun_data_timeseries_filename( &
               & loc_t,par_outdir_name,'timeseries','biop_fexportratio_POFe2POC',string_results_ext)
          loc_string = '% time (yr) / POFe/POC ratio (1.0E3 o/oo) / POC/POFe ratio'
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          write(unit=out,fmt=*,iostat=ios) trim(loc_string)
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
       end if
    END IF
    ! ---------------------------------------------------------------- ! rain ratio export diagnostics
    if (par_bio_POC_CaCO3_target > const_real_nullsmall) THEN
       loc_filename=fun_data_timeseries_filename(loc_t, &
            & par_outdir_name,'timeseries','biop_fexportparam_POC2CaCO3',string_results_ext)
       loc_string = '% time (yr) / (potential, not actual) global mean (area-weighted) CaCO3:POC rain ratio'
       call check_unit(out,__LINE__,__FILE__)
       OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
       call check_iostat(ios,__LINE__,__FILE__)
       write(unit=out,fmt=*,iostat=ios) trim(loc_string)
       call check_iostat(ios,__LINE__,__FILE__)
       CLOSE(unit=out,iostat=ios)
       call check_iostat(ios,__LINE__,__FILE__)
    end if
    ! ---------------------------------------------------------------- !
    ! advanged biological pump
    ! ---------------------------------------------------------------- !
    if (ctrl_save_advanced_biologicalpump) then
       ! ------------------------------------------------------------- ! DINex
       if (ocn_select(io_NO3) .AND. ocn_select(io_NH4)) then
          loc_filename=fun_data_timeseries_filename( &
               & loc_t,par_outdir_name,'timeseries','biop_bio_DINex',string_results_ext &
               & )
          loc_string = '% time (yr) / global mean DINex (mol kg-1)'// &
               & ' / surface mean DINex (mol kg-1) / benthic'//loc_string_Daby//'mean DINex (mol kg-1)'
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          write(unit=out,fmt=*,iostat=ios) trim(loc_string)
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
       END IF
       ! ------------------------------------------------------------- ! biological diagnostics
       DO ib=1,n_diag_bio
          loc_filename=fun_data_timeseries_filename(loc_t, &
               & par_outdir_name,'timeseries_biop_bio',trim(string_diag_bio(ib)),string_results_ext)
          SELECT CASE (ib)
          CASE (idiag_bio_dPO4,idiag_bio_dPO4_1,idiag_bio_dPO4_2,idiag_bio_N2fixation,idiag_bio_NH4assim)
             loc_string = '% time (yr) / integrated global rate (mol yr-1)'
          case default
             loc_string = '% time (yr) / global mean (area-weighted) / global mean (POC export weighted)'
          end select
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          write(unit=out,fmt=*,iostat=ios) trim(loc_string)
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
       end DO
    end if
    ! ---------------------------------------------------------------- !
    ! air-sea gas exchange (ocean->atmosphere flux)
    ! ---------------------------------------------------------------- !
    IF (ctrl_save_hidden_interfacefluxes) THEN
       DO l=3,n_l_atm
          ia = conv_iselected_ia(l)
          loc_filename=fun_data_timeseries_filename( &
               & loc_t,par_outdir_name,'timeseries','interf_focn2atm_'//TRIM(string_atm(ia)),string_results_ext &
               & )
          SELECT CASE (atm_type(ia))
          CASE (0,1)
             loc_string = '% time (yr) / global '//TRIM(string_atm(ia))// ' sea->air transfer flux (mol yr-1) / '//&
                  & 'global '//TRIM(string_atm(ia))// ' density (mol m-2 yr-1)'
          CASE (n_itype_min:n_itype_max)
             loc_string = '% time (yr) / global '//TRIM(string_atm(ia))//' sea->air transfer flux (mol yr-1) / ' //&
                  & 'global '//TRIM(string_atm(ia))//' (o/oo)'
          end SELECT
          SELECT CASE (atm_type(ia))
          CASE (0,1)
             call check_unit(out,__LINE__,__FILE__)
             OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             write(unit=out,fmt=*,iostat=ios) trim(loc_string)
             call check_iostat(ios,__LINE__,__FILE__)
             CLOSE(unit=out,iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
          CASE (n_itype_min:n_itype_max)
             IF (ctrl_save_basic_proxies) THEN
                call check_unit(out,__LINE__,__FILE__)
                OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
                write(unit=out,fmt=*,iostat=ios) trim(loc_string)
                call check_iostat(ios,__LINE__,__FILE__)
                CLOSE(unit=out,iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
             end if
          end SELECT
       END DO
    end IF
    ! ---------------------------------------------------------------- !
    ! ocean->sediment flux
    ! ---------------------------------------------------------------- !
    IF (flag_sedgem .AND. ctrl_save_hidden_interfacefluxes) THEN
       DO l=1,n_l_sed
          is = conv_iselected_is(l)
          loc_filename=fun_data_timeseries_filename( &
               & loc_t,par_outdir_name,'timeseries','interf_focn2sed_'//TRIM(string_sed(is)),string_results_ext &
               & )
          loc_string_title = '% evolution of ocean -> sediment depositional flux of: '//TRIM(string_sed(is))
          loc_string_units = '% units: global flux (mol yr-1), years (age), o/oo (isotopes)'
          ! set header string
          if (par_data_save_aby_Dmin > const_real_nullsmall) then
             loc_string_header = '% time (yr) / ' // &
                  & 'global seafloor / '// &
                  & 'abyssal seafloor '//TRIM(loc_string_Daby)//' / '// &
                  & 'shelf seafloor '//TRIM(loc_string_Dshf)
          else
             loc_string_header = '% time (yr) / ' // &
                  & 'global seafloor'
          end if
          ! print to file
          SELECT CASE (sed_type(is))
          case (n_itype_min:n_itype_max)
             IF (ctrl_save_basic_proxies) THEN
                call check_unit(out,__LINE__,__FILE__)
                OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
                write(unit=out,fmt=*,iostat=ios) trim(loc_string_title)
                write(unit=out,fmt=*,iostat=ios) trim(loc_string_units)
                write(unit=out,fmt=*,iostat=ios) trim(loc_string_header)
                call check_iostat(ios,__LINE__,__FILE__)
                CLOSE(unit=out,iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
             end if
          CASE (par_sed_type_bio,par_sed_type_abio,par_sed_type_POM,par_sed_type_CaCO3,par_sed_type_opal,par_sed_type_det, &
               & par_sed_type_scavenged,par_sed_type_age)
             call check_unit(out,__LINE__,__FILE__)
             OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             write(unit=out,fmt=*,iostat=ios) trim(loc_string_title)
             write(unit=out,fmt=*,iostat=ios) trim(loc_string_units)
             write(unit=out,fmt=*,iostat=ios) trim(loc_string_header)
             call check_iostat(ios,__LINE__,__FILE__)
             CLOSE(unit=out,iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
          end SELECT
       END DO
    END IF
    ! ---------------------------------------------------------------- !
    ! sediment->ocean flux
    ! ---------------------------------------------------------------- !
    IF (flag_sedgem .AND. ctrl_save_hidden_interfacefluxes) THEN
       DO l=1,n_l_ocn
          io = conv_iselected_io(l)
          loc_filename=fun_data_timeseries_filename( &
               & loc_t,par_outdir_name,'timeseries','interf_fsed2ocn_'//TRIM(string_ocn(io)),string_results_ext &
               & )
          loc_string_title = '% evolution of sediment -> ocean efflux of: '//TRIM(string_ocn(io))
          loc_string_units = '% units: global flux (mol yr-1), years (age), o/oo (isotopes)'
          ! set header string
          if (par_data_save_aby_Dmin > const_real_nullsmall) then
             loc_string_header = '% time (yr) / ' // &
                  & 'global seafloor / '// &
                  & 'abyssal seafloor '//TRIM(loc_string_Daby)//' / '// &
                  & 'shelf seafloor '//TRIM(loc_string_Dshf)
          else
             loc_string_header = '% time (yr) / ' // &
                  & 'global seafloor'
          end if
          ! print to file
          SELECT CASE (sed_type(is))
          case (n_itype_min:n_itype_max)
             IF (ctrl_save_basic_proxies) THEN
                call check_unit(out,__LINE__,__FILE__)
                OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
                write(unit=out,fmt=*,iostat=ios) trim(loc_string_title)
                write(unit=out,fmt=*,iostat=ios) trim(loc_string_units)
                write(unit=out,fmt=*,iostat=ios) trim(loc_string_header)
                call check_iostat(ios,__LINE__,__FILE__)
                call check_iostat(ios,__LINE__,__FILE__)
                CLOSE(unit=out,iostat=ios)
             end if
          CASE (par_sed_type_bio,par_sed_type_abio,par_sed_type_POM,par_sed_type_CaCO3,par_sed_type_opal,par_sed_type_det, &
               & par_sed_type_scavenged,par_sed_type_age)
             call check_unit(out,__LINE__,__FILE__)
             OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             write(unit=out,fmt=*,iostat=ios) trim(loc_string_title)
             write(unit=out,fmt=*,iostat=ios) trim(loc_string_units)
             write(unit=out,fmt=*,iostat=ios) trim(loc_string_header)
             call check_iostat(ios,__LINE__,__FILE__)
             CLOSE(unit=out,iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
          end SELECT
       END DO
    END IF
    ! ---------------------------------------------------------------- !
    ! estimted sediment burial fluxes
    ! ---------------------------------------------------------------- !
    ! NOTE: count as primary reservoir exchange and include with ctrl_save_basic_reservoirs
    IF (flag_sedgem .AND. ctrl_save_basic_reservoirs) THEN
       ! estimated CaCO3 burial
       if (ocn_select(io_Ca) .AND. sed_select(is_CaCO3)) then
          loc_filename=fun_data_timeseries_filename( &
               & loc_t,par_outdir_name,'timeseries','geo_fburial_CaCO3',string_results_ext)
          loc_string = '% time (yr) / estimated global CaCO3 burial flux (mol yr-1) / ' // &
               & 'estimated global CaCO3 burial flux density (mol m-2 yr-1)'
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          write(unit=out,fmt=*,iostat=ios) trim(loc_string)
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
       end if
       ! estimated POC burial (correct for CaCO3 dissolution contribution to DIC flux)
       if (ocn_select(io_DIC) .AND. ocn_select(io_Ca) .AND. sed_select(is_POC)) then
          loc_filename=fun_data_timeseries_filename( &
               & loc_t,par_outdir_name,'timeseries','geo_fburial_POC',string_results_ext)
          loc_string = '% time (yr) / estimated global POC burial flux (mol yr-1) / ' // &
               & 'estimated global POC burial flux density (mol m-2 yr-1)'
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          write(unit=out,fmt=*,iostat=ios) trim(loc_string)
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
       end if
       ! estimated POP burial
       if (ocn_select(io_PO4) .AND. sed_select(is_POP)) then
          loc_filename=fun_data_timeseries_filename( &
               & loc_t,par_outdir_name,'timeseries','geo_fburial_POP',string_results_ext)
          loc_string = '% time (yr) / estimated global POP burial flux (mol yr-1) / ' // &
               & 'estimated global POP burial flux density (mol m-2 yr-1)'
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          write(unit=out,fmt=*,iostat=ios) trim(loc_string)
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
       end if
    end if
    ! ---------------------------------------------------------------- !
    ! estimted mineral weathering fluxes
    ! ---------------------------------------------------------------- !
    ! NOTE: count as primary reservoir exchange and include with ctrl_save_basic_reservoirs
    IF (flag_rokgem .AND. ctrl_save_basic_reservoirs) THEN
       IF (ocn_select(io_DIC) .AND. ocn_select(io_Ca) .AND. ocn_select(io_SiO2)) THEN
          ! (1) silicate weathering
          loc_filename=fun_data_timeseries_filename(loc_t, &
               & par_outdir_name,'timeseries','geo_fweather_silicate',string_results_ext &
               & )
          loc_string = '% time (yr) / estimated global silicate weathering (Ca+Mg) flux (mol yr-1)' // &
               & ' [assuming carbonate provides Ca only, silicates Ca and Mg, with no other sources of these cations]'
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          write(unit=out,fmt=*,iostat=ios) trim(loc_string)
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)          
          ! (2) carbonate weathering
          loc_filename=fun_data_timeseries_filename(loc_t, &
               & par_outdir_name,'timeseries','geo_fweather_carbonate',string_results_ext &
               & )
          loc_string = '% time (yr) / estimated global carbonate weathering (Ca) flux (mol yr-1)' // &
               & ' [assuming carbonate provides Ca only, silicates Ca and Mg, with no other sources of these cations]'
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          write(unit=out,fmt=*,iostat=ios) trim(loc_string)
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)  
          ! (3) kerogen weathering
          loc_filename=fun_data_timeseries_filename(loc_t, &
               & par_outdir_name,'timeseries','geo_fweather_kerogen',string_results_ext &
               & )
          loc_string = '% time (yr) / estimated global kerogen weathering (DIC) flux (mol yr-1)' // &
               & ' [assuming there is krogen weathering ... otherwise the diagnosed flux should be very small]'
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          write(unit=out,fmt=*,iostat=ios) trim(loc_string)
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          ! (4) diagnosed volcanic outgassing (at steady state) or imbalance (including outgassing)          
          loc_filename=fun_data_timeseries_filename(loc_t, &
               & par_outdir_name,'timeseries','geo_fweather_CO2ex',string_results_ext &
               & ) 
          loc_string = '% time (yr) / estimated (-ve.) volcanic flux (at steady state) or source-sink imbalance (mol yr-1)' // &
               & ' [for non-steady states, the imbalance includes any volcanic flux]'
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          write(unit=out,fmt=*,iostat=ios) trim(loc_string)
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
       end IF
    end if
    ! ---------------------------------------------------------------- !
    ! weathering solute fluxes
    ! ---------------------------------------------------------------- !
    IF (flag_rokgem .AND. ctrl_save_hidden_interfacefluxes) THEN
       DO l=1,n_l_ocn
          io = conv_iselected_io(l)
          loc_filename=fun_data_timeseries_filename(loc_t, &
               & par_outdir_name,'timeseries_interf_frok2ocn',TRIM(string_ocn(io)),string_results_ext &
               & )
          SELECT CASE (ocn_type(io))
          CASE (1)
             loc_string = '% time (yr) / global '//TRIM(string_ocn(io))//' (mol yr-1)'
          CASE (n_itype_min:n_itype_max)
             loc_string = '% time (yr) / global '//TRIM(string_ocn(io))//' flux (mol yr-1) / global '// &
                  & TRIM(string_ocn(io))//' (o/oo)'
          end SELECT
          SELECT CASE (ocn_type(io))
          CASE (1)
             call check_unit(out,__LINE__,__FILE__)
             OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             write(unit=out,fmt=*,iostat=ios) trim(loc_string)
             call check_iostat(ios,__LINE__,__FILE__)
             CLOSE(unit=out,iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
          CASE (n_itype_min:n_itype_max)
             IF (ctrl_save_basic_proxies) THEN
                call check_unit(out,__LINE__,__FILE__)
                OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
                write(unit=out,fmt=*,iostat=ios) trim(loc_string)
                call check_iostat(ios,__LINE__,__FILE__)
                CLOSE(unit=out,iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
             end if
          end SELECT
       END DO
    end if
    ! ---------------------------------------------------------------- !
    ! preformed tracers
    ! ---------------------------------------------------------------- !
    IF (ctrl_save_hidden_preformedtracers) THEN
       ! ---------------------------------------------------------------- ! preformed tracers
       do io=io_col0,io_col9
          if (ocn_select(io)) then
             select case (io)
             CASE (io_col0)
                if (ocn_select(io_DIC)) then
                   loc_save = .true.
                   loc_filename=fun_data_timeseries_filename( &
                        & loc_t,par_outdir_name,'timeseries','preformed_DIC',string_results_ext &
                        & )
                   loc_string = '% time (yr) / global total preformed DIC (mol) / global mean (mol kg-1)'
                end if
             CASE (io_col1)
                if (ocn_select(io_ALK)) then
                   loc_save = .true.
                   loc_filename=fun_data_timeseries_filename( &
                        & loc_t,par_outdir_name,'timeseries','preformed_ALK',string_results_ext &
                        & )
                   loc_string = '% time (yr) / global total preformed ALK (mol) / global mean (mol kg-1)'
                end if
             CASE (io_col2)
                if (ocn_select(io_O2)) then
                   loc_save = .true.
                   loc_filename=fun_data_timeseries_filename( &
                        & loc_t,par_outdir_name,'timeseries','preformed_O2',string_results_ext &
                        & )
                   loc_string = '% time (yr) / global total preformed O2 (mol) / global mean (mol kg-1)'
                end if
             CASE (io_col3)
                if (ocn_select(io_PO4)) then
                   loc_save = .true.
                   loc_filename=fun_data_timeseries_filename( &
                        & loc_t,par_outdir_name,'timeseries','preformed_PO4',string_results_ext &
                        & )
                   loc_string = '% time (yr) / global total preformed PO4 (mol) / global mean (mol kg-1)'
                end if
             CASE (io_col4)
                if (ocn_select(io_NO3)) then
                   loc_save = .true.
                   loc_filename=fun_data_timeseries_filename( &
                        & loc_t,par_outdir_name,'timeseries','preformed_NO3',string_results_ext &
                        & )
                   loc_string = '% time (yr) / global total preformed NO3 (mol) / global mean (mol kg-1)'
                end if
             CASE (io_col5)
                if (ocn_select(io_Fe) .OR. ocn_select(io_TDFe)) then
                   loc_save = .true.
                   loc_filename=fun_data_timeseries_filename( &
                        & loc_t,par_outdir_name,'timeseries','preformed_Fe',string_results_ext &
                        & )
                   loc_string = '% time (yr) / global total preformed Fe (mol) / global mean (mol kg-1)'
                end if
             CASE (io_col6)
                if (ocn_select(io_SiO2)) then
                   loc_save = .true.
                   loc_filename=fun_data_timeseries_filename( &
                        & loc_t,par_outdir_name,'timeseries','preformed_SiO2',string_results_ext &
                        & )
                   loc_string = '% time (yr) / global total preformed SiO2 (mol) / global mean (mol kg-1)'
                end if
             CASE (io_col7)
                if (ocn_select(io_DIC_13C)) then
                   loc_save = .true.
                   loc_filename=fun_data_timeseries_filename( &
                        & loc_t,par_outdir_name,'timeseries','preformed_d13C',string_results_ext &
                        & )
                   loc_string = '% time (yr) / global total preformed 13C (mol) / d13C (o/oo)'
                   if (.NOT. ocn_select(io_col0)) loc_save = .false.
                end if
             CASE (io_col8)
                if (ocn_select(io_DIC_14C)) then
                   loc_save = .true.
                   loc_filename=fun_data_timeseries_filename( &
                        & loc_t,par_outdir_name,'timeseries','preformed_d14C',string_results_ext &
                        & )
                   loc_string = '% time (yr) / global total preformed 14C (mol) / d14C (o/oo)'
                else
                   loc_save = .true.
                   loc_filename=fun_data_timeseries_filename( &
                        & loc_t,par_outdir_name,'timeseries','preformed_Csoft_d13C',string_results_ext &
                        & )
                   loc_string = '% time (yr) / global total (regenerated, not actually preformed) Csoft 13C (mol) / d13C (o/oo)'
                   if ((.NOT. ctrl_bio_remin_redox_save) .OR. (.NOT. ocn_select(io_col9))) loc_save = .false.
                end if
             CASE (io_col9)
                if (ocn_select(io_DIC)) then
                   loc_save = .true.
                   loc_filename=fun_data_timeseries_filename( &
                        & loc_t,par_outdir_name,'timeseries','preformed_Csoft',string_results_ext &
                        & )
                   loc_string = '% time (yr) / global total (regenerated, not preformed) Csoft (mol) / global mean (mol kg-1)'
                   if (.NOT. ctrl_bio_remin_redox_save) loc_save = .false.
                end if
             end select
             if (loc_save) then
                call check_unit(out,__LINE__,__FILE__)
                OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
                write(unit=out,fmt=*,iostat=ios) trim(loc_string)
                call check_iostat(ios,__LINE__,__FILE__)
                CLOSE(unit=out,iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
             end if
          end if
       END DO
       ! ---------------------------------------------------------------- ! preformed metrics checks
       ! preformed metrics checks
       ! (1) Csoft + pre DIC (should be equal to DIC in the absence of CaCO3 DIC release) (io_col9 + io_col0)
       ! (2) Csoft*(P/C) + pre PO4 (should be equal to PO4) (io_col9 + io_col3)
       ! (3) -Csoft*(P/C)*(O2/P) + pre O2 (should be equal to O2) (io_col9 + io_col2)
       ! (4) Csoft 13C + pre 13C (should be equal to DIC 13C in the absence of CaCO3 DIC 13C release)
       ! (5) Csoft d13C -- contribution of d13C(DIC) that is from Csoft (rather than the d13C of remin Corg itself) 
       ! (1)
       if (ocn_select(io_col9) .AND. ocn_select(io_col0)) then
          loc_filename=fun_data_timeseries_filename( &
               & loc_t,par_outdir_name,'timeseries','preformed_CsoftPLUSpreDIC',string_results_ext &
               & )
          loc_string = '% time (yr) / global total Csoft + pre DIC (mol) / global mean (mol kg-1)'
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          write(unit=out,fmt=*,iostat=ios) trim(loc_string)
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
       end if
       ! (2)
       if (ocn_select(io_col9) .AND. ocn_select(io_col3)) then
          loc_filename=fun_data_timeseries_filename( &
               & loc_t,par_outdir_name,'timeseries','preformed_PCsoftPLUSprePO4',string_results_ext &
               & )
          loc_string = '% time (yr) / global total Csoft*(P/C) + pre PO4 (mol) / global mean (mol kg-1)'
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          write(unit=out,fmt=*,iostat=ios) trim(loc_string)
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
       end if
       ! (3)
       if (ocn_select(io_col9) .AND. ocn_select(io_col2)) then
          loc_filename=fun_data_timeseries_filename( &
               & loc_t,par_outdir_name,'timeseries','preformed_O2PCsoftPLUSpreO2',string_results_ext &
               & )
          loc_string = '% time (yr) / global total -Csoft*(P/C)*(O2/P) + pre O2 (mol) / global mean (mol kg-1)'
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          write(unit=out,fmt=*,iostat=ios) trim(loc_string)
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
       end if
       ! (4)
       if (ocn_select(io_col9) .AND. ocn_select(io_col0) .AND. ocn_select(io_col8) .AND. ocn_select(io_col7) .AND. &
            & (.NOT. ocn_select(io_DIC_14C))) then
          loc_filename=fun_data_timeseries_filename( &
               & loc_t,par_outdir_name,'timeseries','preformed_13CsoftPLUSpre13C',string_results_ext &
               & )
          loc_string = '% time (yr) / global total Csoft Dd13C + pre Dd13C (mol) / d13C (o/oo)'
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          write(unit=out,fmt=*,iostat=ios) trim(loc_string)
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
       end if
       ! (5)
       ! NOTE: calculate the d13C contribution of Csoft to DIC
       if (ocn_select(io_col9) .AND. ocn_select(io_col8) .AND. &
            & (.NOT. ocn_select(io_DIC_14C))) then
          loc_filename=fun_data_timeseries_filename( &
               & loc_t,par_outdir_name,'timeseries','preformed_13Csoft',string_results_ext &
               & )
          loc_string = '% time (yr) / global total Csoft 13C (mol) / Dd13C (contribution to DIC d13C) (o/oo)'
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          write(unit=out,fmt=*,iostat=ios) trim(loc_string)
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
       end if
    end if
    ! ---------------------------------------------------------------- !
    ! GEOCHEMICAL DIAGNOSTICS
    ! ---------------------------------------------------------------- !
    if (ctrl_save_basic_geochemistry) then
       ! ------------------------------------------------------------- ! PRECIP
       DO id=1,n_diag_precip
          if (sed_select(is_diag_precip(id))) then
             loc_filename=fun_data_timeseries_filename(loc_t, &
                  & par_outdir_name,'timeseries_react',trim(string_diag_precip(id)),string_results_ext)
             loc_string = '% time (yr) / global rate (mol yr-1) / mean rate (mol kg-1 yr-1)'
             call check_unit(out,__LINE__,__FILE__)
             OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             write(unit=out,fmt=*,iostat=ios) trim(loc_string)
             call check_iostat(ios,__LINE__,__FILE__)
             CLOSE(unit=out,iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
          end if
       end DO
       ! ------------------------------------------------------------- ! REACTION
       DO id=1,n_diag_react
          if (sed_select(is_diag_react(id))) then
             loc_filename=fun_data_timeseries_filename(loc_t, &
                  & par_outdir_name,'timeseries_react',trim(string_diag_react(id)),string_results_ext)
             loc_string = '% time (yr) / global rate (mol yr-1) / mean rate (mol kg-1 yr-1)'
             call check_unit(out,__LINE__,__FILE__)
             OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             write(unit=out,fmt=*,iostat=ios) trim(loc_string)
             call check_iostat(ios,__LINE__,__FILE__)
             CLOSE(unit=out,iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
          end if
       end DO
       ! ------------------------------------------------------------- ! REDOX
       If (ctrl_save_hidden_redox) then
          DO id=1,n_diag_redox_aq
             loc_filename=fun_data_timeseries_filename(loc_t, &
                  & par_outdir_name,'timeseries_react',trim(string_diag_redox(id)),string_results_ext)
             loc_string = '% time (yr) / global rate (mol yr-1) / mean rate (mol kg-1 yr-1)'
             call check_unit(out,__LINE__,__FILE__)
             OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             write(unit=out,fmt=*,iostat=ios) trim(loc_string)
             call check_iostat(ios,__LINE__,__FILE__)
             CLOSE(unit=out,iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
          end DO
       end if
       ! ------------------------------------------------------------- !
    end if
    ! ---------------------------------------------------------------- !
    ! INVERSION FLUXES
    ! ---------------------------------------------------------------- !
    IF (ctrl_save_hidden_inversion) THEN
       ! ------------------------------------------------------------- ! net atmosphere flux
       ! NOTE: this is the sea-air gas exchange flux PLUS the flux associated with any forcing of the atmosphere
       DO l=3,n_l_atm
          ia = conv_iselected_ia(l)
          loc_filename=fun_data_timeseries_filename( &
               & loc_t,par_outdir_name,'timeseries','forcing_fatm_NET_'//TRIM(string_atm(ia)),string_results_ext &
               & )
          SELECT CASE (atm_type(ia))
          CASE (0,1)
             loc_string = '% time (yr) / global '//TRIM(string_atm(ia))//' flux (mol yr-1) / global '// &
                  & TRIM(string_atm(ia))//' density (mol m-2 yr-1) '//&
                  & ' NOTE: is the atmospheric forcing flux *net* of the sea-air gas exchange flux.'
          CASE (n_itype_min:n_itype_max)
             loc_string = '% time (yr) / global '//TRIM(string_atm(ia))//' flux (mol yr-1) / global '// &
                  & TRIM(string_atm(ia))//' (o/oo)'//&
                  & ' NOTE: is the atmospheric forcing flux *net* of the sea-air gas exchange flux.'
          end SELECT
          SELECT CASE (atm_type(ia))
          CASE (0,1)
             call check_unit(out,__LINE__,__FILE__)
             OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             write(unit=out,fmt=*,iostat=ios) trim(loc_string)
             call check_iostat(ios,__LINE__,__FILE__)
             CLOSE(unit=out,iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
          CASE (n_itype_min:n_itype_max)
             IF (ctrl_save_basic_proxies) THEN
                call check_unit(out,__LINE__,__FILE__)
                OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
                write(unit=out,fmt=*,iostat=ios) trim(loc_string)
                call check_iostat(ios,__LINE__,__FILE__)
                CLOSE(unit=out,iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
             end if
          end SELECT
       END DO
       ! ------------------------------------------------------------- ! forcing flux
       DO l=3,n_l_atm
          ia = conv_iselected_ia(l)
          if (force_flux_atm_select(ia) .OR. force_restore_atm_select(ia)) then
             loc_filename=fun_data_timeseries_filename( &
                  & loc_t,par_outdir_name, &
                  & 'timeseries','forcing_fatm_'//TRIM(string_atm(ia)),string_results_ext &
                  & )
             SELECT CASE (atm_type(ia))
             CASE (0,1)
                loc_string = '% time (yr) / global '//TRIM(string_atm(ia))//' flux (mol yr-1) '//&
                     & ' NOTE: is the instantaneous (per unit time) atmospheric forcing flux.'
             CASE (n_itype_min:n_itype_max)
                loc_string = '% time (yr) / global '//TRIM(string_atm(ia))//' flux (mol yr-1) / global '// &
                     & TRIM(string_atm(ia))//' (o/oo)'//&
                     & ' NOTE: is the instantaneous (per unit time) atmospheric forcing flux.'
             end SELECT
             SELECT CASE (atm_type(ia))
             CASE (0,1,n_itype_min:n_itype_max)
                call check_unit(out,__LINE__,__FILE__)
                OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
                write(unit=out,fmt=*,iostat=ios) trim(loc_string)
                call check_iostat(ios,__LINE__,__FILE__)
                CLOSE(unit=out,iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
             end SELECT
          end if
       END DO
       ! ------------------------------------------------------------- ! forcing flux (alt method) -- atmosphere
       DO l=3,n_l_atm
          ia = conv_iselected_ia(l)
          if (force_flux_atm_select(ia)) then
             loc_filename=fun_data_timeseries_filename( &
                  & loc_t,par_outdir_name, &
                  & 'timeseries','forcing_fatm_AVE_'//TRIM(string_atm(ia)),string_results_ext &
                  & )
             SELECT CASE (atm_type(ia))
             CASE (0,1)
                loc_string = '% time (yr) / global '//TRIM(string_atm(ia))//' flux (mol yr-1) '// &
                     & ' NOTE: annual average atmospheric flux forcing.'
             CASE (n_itype_min:n_itype_max)
                loc_string = '% time (yr) / global '//TRIM(string_atm(ia))//' flux (mol yr-1) / global '// &
                     & TRIM(string_atm(ia))//' (o/oo)'//&
                     & ' NOTE: annual average atmospheric flux forcing.'
             end SELECT
             SELECT CASE (atm_type(ia))
             CASE (0,1,n_itype_min:n_itype_max)
                call check_unit(out,__LINE__,__FILE__)
                OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
                write(unit=out,fmt=*,iostat=ios) trim(loc_string)
                call check_iostat(ios,__LINE__,__FILE__)
                CLOSE(unit=out,iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
             end SELECT
          end if
       END DO
       ! ------------------------------------------------------------- ! forcing flux (alt method) -- ocean
       DO l=3,n_l_ocn
          io = conv_iselected_io(l)
          if (force_flux_ocn_select(io) .OR. ((par_force_restore_ohmega > const_real_nullsmall) .AND. ocn_select(io))) then
             loc_filename=fun_data_timeseries_filename( &
                  & loc_t,par_outdir_name, &
                  & 'timeseries','forcing_focn_AVE'//TRIM(string_ocn(io)),string_results_ext &
                  & )
             SELECT CASE (ocn_type(io))
             CASE (0,1)
                loc_string = '% time (yr) / global '//TRIM(string_ocn(io))//' flux (mol yr-1) '// &
                     & ' NOTE: annual average oceanic flux forcing.'
             CASE (n_itype_min:n_itype_max)
                loc_string = '% time (yr) / global '//TRIM(string_ocn(io))//' flux (mol yr-1) / global '// &
                     & TRIM(string_ocn(io))//' (o/oo)'//&
                     & ' NOTE: annual average oceanic flux forcing.'
             end SELECT
             SELECT CASE (ocn_type(io))
             CASE (0,1,n_itype_min:n_itype_max)
                call check_unit(out,__LINE__,__FILE__)
                OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
                write(unit=out,fmt=*,iostat=ios) trim(loc_string)
                call check_iostat(ios,__LINE__,__FILE__)
                CLOSE(unit=out,iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
             end SELECT
          end if
       END DO
       ! ------------------------------------------------------------- ! misc diagnostics
       ! NOTE: also save diagnozed fluxes from 'normal' pCO2 flux and restoring forcing
       DO idm2D=1,n_diag_misc_2D
          loc_filename = fun_data_timeseries_filename(loc_t, &
               & par_outdir_name,'timeseries','forcing_inversion_' &
               & //trim(string_diag_misc_2D(idm2D)),string_results_ext)
          select case (idm2D)
          case (idiag_misc_2D_FpCO2_13C,idiag_misc_2D_FDIC_13C,idiag_misc_2D_FCa_44Ca)
             loc_string = '% time (yr) / integrated flux (mol) / isotopic composition (o/oo)'//&
                  & ' NOTE: is the integrated (per save interval) diagnosed inversion flux.'
          case default
             loc_string = '% time (yr) / integrated flux (mol)'//&
                  & ' NOTE: is the integrated (per save interval) diagnosed inversion flux.'
          end select
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          write(unit=out,fmt=*,iostat=ios) trim(loc_string)
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
       end DO
    END IF
    ! ---------------------------------------------------------------- !
    ! PROXIES!!!
    ! ---------------------------------------------------------------- !
    If (ctrl_save_basic_proxies) then
       ! ------------------------------------------------------------- ! 14C
       IF (atm_select(ia_pCO2_14C)) THEN
          loc_filename=fun_data_timeseries_filename( &
               & loc_t,par_outdir_name,'timeseries','proxy_atm_D14C',string_results_ext)
          loc_string = '% time (yr) / mean isotopic composition (o/oo)'
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          write(unit=out,fmt=*,iostat=ios) trim(loc_string)
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
       end IF
       ! ------------------------------------------------------------- ! Sr diagnostics
       IF (ocn_select(io_Sr_87Sr) .AND. ocn_select(io_Sr_88Sr)) THEN
          loc_filename=fun_data_timeseries_filename(loc_t, &
               & par_outdir_name,'timeseries','proxy_ocn_Sr',string_results_ext)
          loc_string = '% time (yr) / Sr / 86Sr / 87Sr / 88Sr'
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          write(unit=out,fmt=*,iostat=ios) trim(loc_string)
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          loc_filename=fun_data_timeseries_filename(loc_t, &
               & par_outdir_name,'timeseries','proxy_ocn_r87Sr',string_results_ext)
          loc_string = '% time (yr) / mean ocean 87Sr / mean ocean 87/86 ratio'
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          write(unit=out,fmt=*,iostat=ios) trim(loc_string)
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          loc_filename=fun_data_timeseries_filename(loc_t, &
               & par_outdir_name,'timeseries','proxy_ocn_d88Sr',string_results_ext)
          loc_string = '% time (yr) / mean ocean 88Sr / mean ocean d88Sr (o/oo)'
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          write(unit=out,fmt=*,iostat=ios) trim(loc_string)
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          loc_filename=fun_data_timeseries_filename(loc_t, &
               & par_outdir_name,'timeseries','proxy_fexport_Sr',string_results_ext)
          loc_string = '% time (yr) / Sr / 86Sr / 87Sr / 88Sr'
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          write(unit=out,fmt=*,iostat=ios) trim(loc_string)
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          IF (flag_sedgem) THEN
             ! (1) OCN -> SED FLUXES
             loc_filename=fun_data_timeseries_filename(loc_t, &
                  & par_outdir_name,'timeseries','proxy_focnsed_Sr',string_results_ext)
             loc_string = '% time (yr) / Sr (mol yr-1) / 86Sr (mol yr-1) / 87Sr (mol yr-1) / 88Sr (mol yr-1)'
             call check_unit(out,__LINE__,__FILE__)
             OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             write(unit=out,fmt=*,iostat=ios) trim(loc_string)
             call check_iostat(ios,__LINE__,__FILE__)
             CLOSE(unit=out,iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             loc_filename=fun_data_timeseries_filename(loc_t, &
                  & par_outdir_name,'timeseries','proxy_focnsed_r87Sr',string_results_ext)
             loc_string = '% time (yr) / 87Sr flux (mol yr-1) / 87/86 ratio'
             call check_unit(out,__LINE__,__FILE__)
             OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             write(unit=out,fmt=*,iostat=ios) trim(loc_string)
             call check_iostat(ios,__LINE__,__FILE__)
             CLOSE(unit=out,iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             loc_filename=fun_data_timeseries_filename(loc_t, &
                  & par_outdir_name,'timeseries','proxy_focnsed_d88Sr',string_results_ext)
             loc_string = '% time (yr) / 88Sr flux (mol yr-1) / flux d88Sr (o/oo)'
             call check_unit(out,__LINE__,__FILE__)
             OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             write(unit=out,fmt=*,iostat=ios) trim(loc_string)
             call check_iostat(ios,__LINE__,__FILE__)
             CLOSE(unit=out,iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             ! (2) SED -> OCN FLUXES
             loc_filename=fun_data_timeseries_filename(loc_t, &
                  & par_outdir_name,'timeseries','proxy_fsedocn_Sr',string_results_ext)
             loc_string = '% time (yr) / Sr (mol yr-1) / 86Sr (mol yr-1) / 87Sr (mol yr-1) / 88Sr (mol yr-1)'
             call check_unit(out,__LINE__,__FILE__)
             OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             write(unit=out,fmt=*,iostat=ios) trim(loc_string)
             call check_iostat(ios,__LINE__,__FILE__)
             CLOSE(unit=out,iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             loc_filename=fun_data_timeseries_filename(loc_t, &
                  & par_outdir_name,'timeseries','proxy_fsedocn_r87Sr',string_results_ext)
             loc_string = '% time (yr) / 87Sr flux (mol yr-1) / 87/86 ratio'
             call check_unit(out,__LINE__,__FILE__)
             OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             write(unit=out,fmt=*,iostat=ios) trim(loc_string)
             call check_iostat(ios,__LINE__,__FILE__)
             CLOSE(unit=out,iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             loc_filename=fun_data_timeseries_filename(loc_t, &
                  & par_outdir_name,'timeseries','proxy_fsedocn_d88Sr',string_results_ext)
             loc_string = '% time (yr) / 88Sr flux (mol yr-1) / flux d88Sr (o/oo)'
             call check_unit(out,__LINE__,__FILE__)
             OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             write(unit=out,fmt=*,iostat=ios) trim(loc_string)
             call check_iostat(ios,__LINE__,__FILE__)
             CLOSE(unit=out,iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
          end IF
       end if
       ! ------------------------------------------------------------- ! Os diagnostics
       IF (ocn_select(io_Os_187Os) .AND. ocn_select(io_Os_188Os)) THEN
          loc_filename=fun_data_timeseries_filename(loc_t, &
               & par_outdir_name,'timeseries','proxy_ocn_Os',string_results_ext)
          loc_string = '% time (yr) / Os / 188Os / 187Os / 192Os'
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          write(unit=out,fmt=*,iostat=ios) trim(loc_string)
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          loc_filename=fun_data_timeseries_filename(loc_t, &
               & par_outdir_name,'timeseries','proxy_ocn_r187Os',string_results_ext)
          loc_string = '% time (yr) / mean ocean 187Os / mean ocean 187/188 ratio'
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          write(unit=out,fmt=*,iostat=ios) trim(loc_string)
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          if (flag_rokgem) then
             loc_filename=fun_data_timeseries_filename(loc_t, &
                  & par_outdir_name,'timeseries','proxy_fweather_Os',string_results_ext)
             loc_string = '% time (yr) / Os (mol yr-1) / 188Os (mol yr-1) / 187Os (mol yr-1) / 192Os (mol yr-1)'
             call check_unit(out,__LINE__,__FILE__)
             OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             write(unit=out,fmt=*,iostat=ios) trim(loc_string)
             call check_iostat(ios,__LINE__,__FILE__)
             CLOSE(unit=out,iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             loc_filename=fun_data_timeseries_filename(loc_t, &
                  & par_outdir_name,'timeseries','proxy_fweather_r187Os',string_results_ext)
             loc_string = '% time (yr) / weathering 187Os (mol yr-1) / weathering 187/188 ratio'
             call check_unit(out,__LINE__,__FILE__)
             OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             write(unit=out,fmt=*,iostat=ios) trim(loc_string)
             call check_iostat(ios,__LINE__,__FILE__)
             CLOSE(unit=out,iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
          end if
          if (force_flux_ocn_select(io_Os_187Os) .AND. force_flux_ocn_select(io_Os_188Os)) then
             loc_filename=fun_data_timeseries_filename(loc_t,par_outdir_name, &
                  & 'timeseries_diag_misc','proxy_forcing_r187Os',string_results_ext)
             loc_string = '% time (yr) / 187Os (mol yr-1) / 187/188 ratio'
             call check_unit(out,__LINE__,__FILE__)
             OPEN(unit=out,file=loc_filename,action='write',status='replace',iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             write(unit=out,fmt=*,iostat=ios) trim(loc_string)
             call check_iostat(ios,__LINE__,__FILE__)
             CLOSE(unit=out,iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
          end if
       end if
    end if
    ! ---------------------------------------------------------------- !
    ! END
    ! ---------------------------------------------------------------- !
  END SUBROUTINE sub_init_data_save_runtime
  ! ****************************************************************************************************************************** !

  
  ! ****************************************************************************************************************************** !
  ! SAVE RUN-TIME DATA
  SUBROUTINE sub_data_save_runtime(dum_yr_save,dum_t,dum_dtyr)
    USE genie_util, ONLY:check_unit,check_iostat
    ! ---------------------------------------------------------------- !
    ! dummy arguments
    ! ---------------------------------------------------------------- !
    REAL,INTENT(in)::dum_yr_save,dum_t,dum_dtyr
    ! ---------------------------------------------------------------- !
    ! DEFINE LOCAL VARIABLES
    ! ---------------------------------------------------------------- !
    INTEGER::l,io,ia,is,ic,ios,idm2D
    integer::ib,id
    REAL::loc_t
    real::loc_opsi_scale,loc_sigNORM,loc_rsig
    real::loc_ocn_tot_M,loc_ocn_tot_M_sur,loc_ocn_tot_A
    real::loc_sig,loc_sig_sur,loc_sig_opn,loc_sig_ben,loc_sig_aby,loc_sig_shf
    real::loc_tot,loc_frac,loc_standard
    real::loc_d13C,loc_d14C
    CHARACTER(len=255)::loc_filename
    REAL,DIMENSION(n_carbisor)::loc_carbisor
    logical::loc_save
    ! ---------------------------------------------------------------- !
    ! set-up local constants
    ! ---------------------------------------------------------------- !
    ! calculate local opsi conversion constant
    loc_opsi_scale = goldstein_dsc*goldstein_usc*const_rEarth*1.0E-6
    ! total ocean mass
    loc_ocn_tot_M = int_ocn_tot_M_sig/int_t_sig
    ! ocean surface mass
    loc_ocn_tot_M_sur = int_ocn_tot_M_sur_sig/int_t_sig
    ! ocean surface area
    loc_ocn_tot_A = sum(phys_ocn(ipo_A,:,:,n_k))
    ! local time
    loc_t = dum_yr_save
    ! ---------------------------------------------------------------- !
    ! initialize local arrays
    ! ---------------------------------------------------------------- !
    loc_carbisor(:) = 0.0
    ! ---------------------------------------------------------------- !
    ! CLIMATE
    ! ---------------------------------------------------------------- !
    if (ctrl_save_hidden_climate) then
       ! atmosphere
       loc_filename = fun_data_timeseries_filename(loc_t,par_outdir_name,'timeseries','climate_SAT',string_results_ext)
       loc_sig = int_ocnatm_sig(ia_T)/int_t_sig
       OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
       WRITE(unit=out,fmt='(f12.3,f12.6)',iostat=ios) &
            & loc_t,                                  &
            & loc_sig
       CLOSE(unit=out,iostat=ios)
       loc_filename = fun_data_timeseries_filename(loc_t,par_outdir_name,'timeseries','climate_humidity',string_results_ext)
       loc_sig = int_ocnatm_sig(ia_q)/int_t_sig
       OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
       WRITE(unit=out,fmt='(f12.3,f12.6)',iostat=ios) &
            & loc_t,                                  &
            & loc_sig
       CLOSE(unit=out,iostat=ios)
       ! ocean surface
       loc_filename = fun_data_timeseries_filename(loc_t,par_outdir_name,'timeseries','climate_SST',string_results_ext)
       loc_sig = int_ocn_sur_sig(io_T)/int_t_sig - const_zeroC
       OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
       WRITE(unit=out,fmt='(f12.3,f12.6)',iostat=ios) &
            & loc_t,                                  &
            & loc_sig
       CLOSE(unit=out,iostat=ios)
       loc_filename = fun_data_timeseries_filename(loc_t,par_outdir_name,'timeseries','climate_SSS',string_results_ext)
       loc_sig = int_ocn_sur_sig(io_S)/int_t_sig
       OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
       WRITE(unit=out,fmt='(f12.3,f12.6)',iostat=ios) &
            & loc_t,                                  &
            & loc_sig
       CLOSE(unit=out,iostat=ios)
    end if
    ! ---------------------------------------------------------------- !
    ! misc climate
    ! ---------------------------------------------------------------- !
    IF (ctrl_save_hidden_climate) THEN
       ! ------------------------------------------------------------- ! seaice
       loc_filename=fun_data_timeseries_filename( &
            & dum_t,par_outdir_name,'timeseries','climate_seaice',string_results_ext)
       call check_unit(out,__LINE__,__FILE__)
       OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
       call check_iostat(ios,__LINE__,__FILE__)
       if (ctrl_save_hidden_extra) then
          WRITE(unit=out,fmt='(f12.3,e12.4,f9.3,e12.4,f9.3)',iostat=ios) &
               & loc_t, &
               & (int_misc_seaice_sig/int_t_sig), &
               & 100.0*(1.0/SUM(phys_ocn(ipo_A,:,:,n_k)))*int_misc_seaice_sig/int_t_sig, &
               & (int_misc_seaice_sig_vol/int_t_sig), &
               & (int_misc_seaice_sig_th/int_t_sig)
       else
          WRITE(unit=out,fmt='(f12.3,f9.3)',iostat=ios) &
               & loc_t, &
               & 100.0*(1.0/SUM(phys_ocn(ipo_A,:,:,n_k)))*int_misc_seaice_sig/int_t_sig
       end if
       call check_iostat(ios,__LINE__,__FILE__)
       CLOSE(unit=out,iostat=ios)
       call check_iostat(ios,__LINE__,__FILE__)
       ! ------------------------------------------------------------- ! OPSI
       loc_filename=fun_data_timeseries_filename( &
            & dum_t,par_outdir_name,'timeseries','climate_opsi',string_results_ext)
       call check_unit(out,__LINE__,__FILE__)
       OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
       call check_iostat(ios,__LINE__,__FILE__)
       if (goldstein_jsf < n_j) then
          WRITE(unit=out,fmt='(f12.3,4f9.3)',iostat=ios)          &
               & loc_t,                                           &
               & loc_opsi_scale*int_misc_opsid_min_sig/int_t_sig, &
               & loc_opsi_scale*int_misc_opsid_max_sig/int_t_sig, &
               & loc_opsi_scale*int_misc_opsia_min_sig/int_t_sig, &
               & loc_opsi_scale*int_misc_opsia_max_sig/int_t_sig
       else
          WRITE(unit=out,fmt='(f12.3,2f9.3)',iostat=ios)          &
               & loc_t,                                           &
               & loc_opsi_scale*int_misc_opsid_min_sig/int_t_sig, &
               & loc_opsi_scale*int_misc_opsid_max_sig/int_t_sig
       end if
       call check_iostat(ios,__LINE__,__FILE__)
       CLOSE(unit=out,iostat=ios)
       call check_iostat(ios,__LINE__,__FILE__)
       ! ------------------------------------------------------------- ! SLT
       loc_filename = fun_data_timeseries_filename( &
            & dum_t,par_outdir_name,'timeseries','climate_SLT',string_results_ext)
       call check_unit(out,__LINE__,__FILE__)
       OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
       call check_iostat(ios,__LINE__,__FILE__)
       WRITE(unit=out,fmt='(f12.3,f12.6)',iostat=ios) loc_t,int_misc_SLT_sig/int_t_sig
       call check_iostat(ios,__LINE__,__FILE__)
       CLOSE(unit=out,iostat=ios)
       call check_iostat(ios,__LINE__,__FILE__)
       ! ------------------------------------------------------------- ! insolation (ocnatm grid) at top of atmosphere
       loc_filename=fun_data_timeseries_filename( &
            & dum_t,par_outdir_name,'timeseries','climate_insol',string_results_ext)
       call check_unit(out,__LINE__,__FILE__)
       OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
       call check_iostat(ios,__LINE__,__FILE__)
       WRITE(unit=out,fmt='(f12.3,3e14.6)',iostat=ios) &
            & loc_t, &
            & (int_misc_ocn_solfor_sig/int_t_sig), &
            & snap_misc_ocn_solfor_N_sig, &
            & snap_misc_ocn_solfor_S_sig
       call check_iostat(ios,__LINE__,__FILE__)
       CLOSE(unit=out,iostat=ios)
       call check_iostat(ios,__LINE__,__FILE__)
       ! ------------------------------------------------------------- ! SW flux (ocnatm grid) at surface (accounted for albedo)
       loc_filename=fun_data_timeseries_filename( &
            & dum_t,par_outdir_name,'timeseries','climate_swflux',string_results_ext)
       call check_unit(out,__LINE__,__FILE__)
       OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
       call check_iostat(ios,__LINE__,__FILE__)
       WRITE(unit=out,fmt='(f12.3,e14.6)',iostat=ios) &
            & loc_t, &
            & (int_misc_ocn_fxsw_sig/int_t_sig)
       call check_iostat(ios,__LINE__,__FILE__)
       CLOSE(unit=out,iostat=ios)
       call check_iostat(ios,__LINE__,__FILE__)
       ! ---------------------------------------------------------------- ! age tracers
       IF (ctrl_force_ocn_age) THEN
          loc_filename=fun_data_timeseries_filename( &
               & dum_t,par_outdir_name,'timeseries','climate_ventilation_age',string_results_ext)
          loc_sig     = int_misc_age_sig
          loc_sig_sur = int_misc_age_sur_sig
          loc_sig_ben = int_misc_age_ben_sig
          loc_sig_aby = int_misc_age_aby_sig
          loc_sig_shf = int_misc_age_shf_sig
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          if (par_data_save_aby_Dmin > const_real_nullsmall) then
             if (ctrl_save_hidden_extra) then
                WRITE(unit=out,fmt='(f12.3,5f12.3)',iostat=ios) &
                     & loc_t,                                   &
                     & loc_sig,                                 &
                     & loc_sig_sur,                             &
                     & loc_sig_ben,                             &
                     & loc_sig_aby,                             &
                     & loc_sig_shf
             else
                WRITE(unit=out,fmt='(f12.3,3f12.3)',iostat=ios) &
                     & loc_t,                                   &
                     & loc_sig_ben,                             &
                     & loc_sig_aby,                             &
                     & loc_sig_shf
             end if
          else
             WRITE(unit=out,fmt='(f12.3,f12.3)',iostat=ios) &
                  & loc_t,                                   &
                  & loc_sig_ben
          end if
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
       end if
    end if
    ! ---------------------------------------------------------------- !
    ! ATMOSPHERE TRACERS
    ! ---------------------------------------------------------------- !
    ! NOTE: write data both as the total inventory, and as the equivalent mean partial pressure
    ! NOTE: simple conversion factor from atm to mol is used
    ! NOTE: hide (as 'extra' output) atmospheric temp and humidity becasue they are already saved as 'climate' variables
    ! NOTE: SAT is already in units of degrees C
    IF (ctrl_save_basic_reservoirs) THEN
       DO l=1,n_l_atm
          ia = conv_iselected_ia(l)
          loc_filename=fun_data_timeseries_filename( &
               & dum_t,par_outdir_name,'timeseries','atm_'//TRIM(string_atm(ia)),string_results_ext &
               & )
          ! calculate values to be written out
          SELECT CASE (atm_type(ia))
          case (n_itype_min:n_itype_max)
             loc_frac = int_ocnatm_sig(ia)/int_t_sig
             loc_sig  = fun_calc_isotope_delta(int_ocnatm_sig(atm_dep(ia)),int_ocnatm_sig(ia),loc_standard,.FALSE.,const_nulliso)
          case default
             loc_sig  = int_ocnatm_sig(ia)/int_t_sig
          END SELECT
          ! write data
          SELECT CASE (atm_type(ia))
          CASE (0)
             call check_unit(out,__LINE__,__FILE__)
             OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             WRITE(unit=out,fmt='(f12.3,f12.6)',iostat=ios) &
                  & loc_t, &
                  & loc_sig
             call check_iostat(ios,__LINE__,__FILE__)
             CLOSE(unit=out,iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
          CASE (1)
             call check_unit(out,__LINE__,__FILE__)
             OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             if (ctrl_save_hidden_extra) then
                WRITE(unit=out,fmt='(f12.3,e20.12,e14.6)',iostat=ios) &
                     & loc_t, &
                     & conv_atm_mol*loc_sig, &
                     & loc_sig
             else
                WRITE(unit=out,fmt='(f12.3,e14.6)',iostat=ios) &
                     & loc_t, &
                     & loc_sig
             end if
             call check_iostat(ios,__LINE__,__FILE__)
             CLOSE(unit=out,iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
          case (n_itype_min:n_itype_max)
             IF (ctrl_save_basic_proxies) THEN
                call check_unit(out,__LINE__,__FILE__)
                OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
                if (ctrl_save_hidden_extra) then
                   WRITE(unit=out,fmt='(f12.3,e20.12,f14.3)',iostat=ios) &
                        & loc_t, &
                        & conv_atm_mol*loc_frac, &
                        & loc_sig
                else
                   WRITE(unit=out,fmt='(f12.3,f14.6)',iostat=ios) &
                        & loc_t, &
                        & loc_sig
                end if
                call check_iostat(ios,__LINE__,__FILE__)
                CLOSE(unit=out,iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
             end if
          end select
       END DO
    END IF
    ! ---------------------------------------------------------------- !
    ! ocean tracers
    ! ---------------------------------------------------------------- !
    ! NOTE: write data both as the total inventory, and as the equivalent mean concentration
    ! NOTE: calculating deltas, time-integrated tracers do not both need to be divided by int_t_sig (the scaling cancels out ...)
    IF (ctrl_save_basic_reservoirs) THEN
       DO l=1,n_l_ocn
          io = conv_iselected_io(l)
          loc_filename=fun_data_timeseries_filename( &
               & dum_t,par_outdir_name,'timeseries','ocn_'//TRIM(string_ocn(io)),string_results_ext &
               & )
          loc_standard = const_standards(ocn_type(io))
          ! calculate values to be written out
          SELECT CASE (ocn_type(io))
          case (n_itype_min:n_itype_max)
             loc_frac = int_ocn_sig(io)/int_t_sig          
             loc_sig      = fun_calc_isotope_delta(int_ocn_sig(ocn_dep(io)),int_ocn_sig(io),loc_standard,.FALSE.,const_nulliso)
             loc_sig_sur  = fun_calc_isotope_delta(int_ocn_sur_sig(ocn_dep(io)),int_ocn_sur_sig(io), &
                  & loc_standard,.FALSE.,const_nulliso)
             loc_sig_opn  = fun_calc_isotope_delta(int_ocn_opn_sig(ocn_dep(io)),int_ocn_opn_sig(io), &
                  & loc_standard,.FALSE.,const_nulliso)
             loc_sig_ben  = fun_calc_isotope_delta(int_ocn_ben_sig(ocn_dep(io)),int_ocn_ben_sig(io), &
                  & loc_standard,.FALSE.,const_nulliso)
             loc_sig_aby  = fun_calc_isotope_delta(int_ocn_aby_sig(ocn_dep(io)),int_ocn_aby_sig(io), &
                  & loc_standard,.FALSE.,const_nulliso)
             loc_sig_shf  = fun_calc_isotope_delta(int_ocn_shf_sig(ocn_dep(io)),int_ocn_shf_sig(io), &
                  & loc_standard,.FALSE.,const_nulliso)
          case default
             If (io == io_T) then
                loc_sig     = int_ocn_sig(io)/int_t_sig - const_zeroC
                loc_sig_sur = int_ocn_sur_sig(io)/int_t_sig - const_zeroC
                loc_sig_opn = int_ocn_opn_sig(io)/int_t_sig - const_zeroC
                loc_sig_ben = int_ocn_ben_sig(io)/int_t_sig - const_zeroC
                loc_sig_aby = int_ocn_aby_sig(io)/int_t_sig - const_zeroC
                loc_sig_shf = int_ocn_shf_sig(io)/int_t_sig - const_zeroC
             else
                loc_sig     = int_ocn_sig(io)/int_t_sig
                loc_sig_sur = int_ocn_sur_sig(io)/int_t_sig
                loc_sig_opn = int_ocn_opn_sig(io)/int_t_sig
                loc_sig_ben = int_ocn_ben_sig(io)/int_t_sig
                loc_sig_aby = int_ocn_aby_sig(io)/int_t_sig
                loc_sig_shf = int_ocn_shf_sig(io)/int_t_sig
             end If
          END SELECT
          ! write data
          SELECT CASE (ocn_type(io))
          CASE (0)
             call check_unit(out,__LINE__,__FILE__)
             OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             if (par_data_save_aby_Dmin > const_real_nullsmall) then
                if (ctrl_save_hidden_extra) then
                   WRITE(unit=out,fmt='(f12.3,6f12.6)',iostat=ios) &
                        & loc_t,                                   &
                        & loc_sig,                                 &
                        & loc_sig_sur,                             &
                        & loc_sig_opn,                             &
                        & loc_sig_ben,                             &
                        & loc_sig_aby,                             &
                        & loc_sig_shf
                else
                   WRITE(unit=out,fmt='(f12.3,5f12.6)',iostat=ios) &
                        & loc_t,                                   &
                        & loc_sig,                                 &
                        & loc_sig_sur,                             &
                        & loc_sig_ben,                             &
                        & loc_sig_aby,                             &
                        & loc_sig_shf
                end if
             else
                WRITE(unit=out,fmt='(f12.3,3f12.6)',iostat=ios) &
                     & loc_t,                                   &
                     & loc_sig,                                 &
                     & loc_sig_sur,                             &
                     & loc_sig_ben
             end if
             call check_iostat(ios,__LINE__,__FILE__)
             CLOSE(unit=out,iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
          case (n_itype_min:n_itype_max)
             IF (ctrl_save_basic_proxies) THEN
                call check_unit(out,__LINE__,__FILE__)
                OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
                if (par_data_save_aby_Dmin > const_real_nullsmall) then
                   if (ctrl_save_hidden_extra) then
                      WRITE(unit=out,fmt='(f12.3,e20.12,6f12.6)',iostat=ios) &
                           & loc_t,                                   &
                           & loc_ocn_tot_M*loc_frac,                  &
                           & loc_sig,                                 &
                           & loc_sig_sur,                             &
                           & loc_sig_opn,                             &
                           & loc_sig_ben,                             &
                           & loc_sig_aby,                             &
                           & loc_sig_shf
                   else
                      WRITE(unit=out,fmt='(f12.3,5f12.6)',iostat=ios) &
                           & loc_t,                                   &
                           & loc_sig,                                 &
                           & loc_sig_sur,                             &
                           & loc_sig_ben,                             &
                           & loc_sig_aby,                             &
                           & loc_sig_shf
                   end if
                else
                   WRITE(unit=out,fmt='(f12.3,3f12.6)',iostat=ios) &
                        & loc_t,                                   &
                        & loc_sig,                                 &
                        & loc_sig_sur,                             &
                        & loc_sig_ben
                end if
                call check_iostat(ios,__LINE__,__FILE__)
                CLOSE(unit=out,iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
             end IF
          CASE default
             call check_unit(out,__LINE__,__FILE__)
             OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             if (par_data_save_aby_Dmin > const_real_nullsmall) then
                if (ctrl_save_hidden_extra) then
                   WRITE(unit=out,fmt='(f12.3,e20.12,6e14.6)',iostat=ios) &
                        & loc_t,                                   &
                        & loc_ocn_tot_M*loc_sig,                   &
                        & loc_sig,                                 &
                        & loc_sig_sur,                             &
                        & loc_sig_opn,                             &
                        & loc_sig_ben,                             &
                        & loc_sig_aby,                             &
                        & loc_sig_shf
                else
                   WRITE(unit=out,fmt='(f12.3,5e14.6)',iostat=ios) &
                        & loc_t,                                   &
                        & loc_sig,                                 &
                        & loc_sig_sur,                             &
                        & loc_sig_ben,                             &
                        & loc_sig_aby,                             &
                        & loc_sig_shf
                end if
             else
                WRITE(unit=out,fmt='(f12.3,3e14.6)',iostat=ios) &
                     & loc_t,                                   &
                     & loc_sig,                                 &
                     & loc_sig_sur,                             &
                     & loc_sig_ben
             end if
             call check_iostat(ios,__LINE__,__FILE__)
             CLOSE(unit=out,iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
          END SELECT
       END DO
    END IF
    ! ---------------------------------------------------------------- !
    ! core-top sediment composition
    ! ---------------------------------------------------------------- !
    ! NOTE: the call to fun_sed_coretop made in populating <loc_sed_coretop> has already made the necessary type conversions
    !       for solid tracers as wt%, isotopes in per mill, and recovery of the carbonate 'age' value
    IF (flag_sedgem .AND. ctrl_save_basic_reservoirs) THEN
       DO l=1,n_l_sed
          is = conv_iselected_is(l)
          loc_filename=fun_data_timeseries_filename( &
               & dum_t,par_outdir_name,'timeseries','sed_'//TRIM(string_sed(is)),string_results_ext &
               & )
          loc_standard = const_standards(ocn_type(io))
          ! calculate values to be written out
          loc_sig_ben = int_ocnsed_ben_sig(is)/int_t_sig
          loc_sig_aby = int_ocnsed_aby_sig(is)/int_t_sig
          loc_sig_shf = int_ocnsed_shf_sig(is)/int_t_sig
          ! write data
          SELECT CASE (sed_type(is))
          case (n_itype_min:n_itype_max)
             IF (ctrl_save_basic_proxies) THEN
                call check_unit(out,__LINE__,__FILE__)
                OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
                if (par_data_save_aby_Dmin > const_real_nullsmall) then
                   WRITE(unit=out,fmt='(f12.3,3f14.3)',iostat=ios) &
                        & loc_t, &
                        & loc_sig_ben, &
                        & loc_sig_aby, &
                        & loc_sig_shf
                else
                   WRITE(unit=out,fmt='(f12.3,f14.3)',iostat=ios) &
                        & loc_t, &
                        & loc_sig_ben
                end if
                call check_iostat(ios,__LINE__,__FILE__)
                CLOSE(unit=out,iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
             end if
          case default
             call check_unit(out,__LINE__,__FILE__)
             OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             if (par_data_save_aby_Dmin > const_real_nullsmall) then
                WRITE(unit=out,fmt='(f12.3,3f14.3)',iostat=ios) &
                     & loc_t, &
                     & loc_sig_ben, &
                     & loc_sig_aby, &
                     & loc_sig_shf
             else
                WRITE(unit=out,fmt='(f12.3,f14.3)',iostat=ios) &
                     & loc_t, &
                     & loc_sig_ben
             end if
             call check_iostat(ios,__LINE__,__FILE__)
             CLOSE(unit=out,iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
          end select
       END DO
    END IF
    ! ---------------------------------------------------------------- !
    ! ocean carbonate chemistry
    ! ---------------------------------------------------------------- !
    if (ctrl_save_basic_geochemistry) then
       if (ocn_select(io_DIC) .AND. ocn_select(io_ALK)) then
          ! calculate isotopic properties of CO2(aq), HCO3-, and CO32-
          if (ocn_select(io_DIC_13C)) then
             call sub_calc_carb_r13C( &
                  & int_ocn_opn_sig(io_T)/int_t_sig, &
                  & int_ocn_opn_sig(io_DIC)/int_t_sig, &
                  & int_ocn_opn_sig(io_DIC_13C)/int_t_sig, &
                  & int_carb_sur_sig(:)/int_t_sig, &
                  & loc_carbisor(:) &
                  & )
          end IF
          ! write ocean carbonate chemistry data
          ! NOTE: also write d13C isotopic properties of surface carbonate species (CO2(aq), HCO3-, and CO32-) if selected
          DO ic=1,n_carb
             loc_filename=fun_data_timeseries_filename( &
                  & dum_t,par_outdir_name,'timeseries','carbchem_'//TRIM(string_carb(ic)),string_results_ext &
                  & )
             ! calculate values to be written out
             loc_sig_sur = int_carb_sur_sig(ic)/int_t_sig
             loc_sig_opn = int_carb_opn_sig(ic)/int_t_sig
!!$             loc_sig_ben = int_carb_ben_sig(ic)/int_t_sig
!!$             loc_sig_aby = int_carb_aby_sig(ic)/int_t_sig
!!$             loc_sig_shf = int_carb_shf_sig(ic)/int_t_sig
             ! write data
             IF (ctrl_save_advanced_geochemistry) THEN
                call check_unit(out,__LINE__,__FILE__)
                OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
                SELECT CASE (ic)
                CASE (ic_pHsws,ic_ohm_cal,ic_ohm_arg)
                   if (par_data_save_aby_Dmin > const_real_nullsmall) then
                      if (ctrl_save_hidden_extra) then
                         WRITE(unit=out,fmt='(f12.3,2f12.6)',iostat=ios) &
                              & loc_t,                                   &
                              & loc_sig_sur,                             &
                              & loc_sig_opn
!!$                         WRITE(unit=out,fmt='(f12.3,5f12.6)',iostat=ios) &
!!$                              & loc_t,                                   &
!!$                              & loc_sig_sur,                             &
!!$                              & loc_sig_opn,                             &
!!$                              & loc_sig_ben,                             &
!!$                              & loc_sig_aby,                             &
!!$                              & loc_sig_shf
                      else
                         WRITE(unit=out,fmt='(f12.3,f12.6)',iostat=ios) &
                              & loc_t,                                   &
                              & loc_sig_sur
!!$                         WRITE(unit=out,fmt='(f12.3,4f12.6)',iostat=ios) &
!!$                              & loc_t,                                   &
!!$                              & loc_sig_sur,                             &
!!$                              & loc_sig_ben,                             &
!!$                              & loc_sig_aby,                             &
!!$                              & loc_sig_shf
                      end if
                   else
                      WRITE(unit=out,fmt='(f12.3,2f12.6)',iostat=ios) &
                           & loc_t,                                   &
                           & loc_sig_sur,                             &
                           & loc_sig_ben
                   end if
                CASE (ic_conc_CO2,ic_conc_HCO3,ic_conc_CO3)
                   if (ctrl_save_basic_proxies .AND. ocn_select(io_DIC_13C)) then
                      WRITE(unit=out,fmt='(f12.3,2f12.6)',iostat=ios) &
                           & loc_t,                                   &
                           & loc_sig_sur,                              &
                           & fun_calc_isotope_delta &
                           & (loc_sig_sur,loc_carbisor(ic - 1)*loc_sig_sur,const_standards(11),.FALSE.,const_nulliso)
                   else
                      WRITE(unit=out,fmt='(f12.3,f12.6)',iostat=ios) &
                           & loc_t,                                   &
                           & loc_sig_sur
                   end if
                CASE default
                   WRITE(unit=out,fmt='(f12.3,f12.6)',iostat=ios) &
                        & loc_t,                                   &
                        & loc_sig_sur
                end SELECT
                call check_iostat(ios,__LINE__,__FILE__)
                CLOSE(unit=out,iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)                
             else
                SELECT CASE (ic)
                CASE (ic_pHsws,ic_conc_CO2,ic_conc_CO3,ic_conc_HCO3,ic_ohm_cal,ic_ohm_arg,ic_RF0)
                   call check_unit(out,__LINE__,__FILE__)
                   OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
                   call check_iostat(ios,__LINE__,__FILE__)
                   SELECT CASE (ic)
                   CASE (ic_pHsws,ic_ohm_cal,ic_ohm_arg)
                      if (par_data_save_aby_Dmin > const_real_nullsmall) then
                         if (ctrl_save_hidden_extra) then
                         WRITE(unit=out,fmt='(f12.3,2f12.6)',iostat=ios) &
                              & loc_t,                                   &
                              & loc_sig_sur,                             &
                              & loc_sig_opn
!!$                         WRITE(unit=out,fmt='(f12.3,5f12.6)',iostat=ios) &
!!$                              & loc_t,                                   &
!!$                              & loc_sig_sur,                             &
!!$                              & loc_sig_opn,                             &
!!$                              & loc_sig_ben,                             &
!!$                              & loc_sig_aby,                             &
!!$                              & loc_sig_shf
                      else
                         WRITE(unit=out,fmt='(f12.3,f12.6)',iostat=ios) &
                              & loc_t,                                   &
                              & loc_sig_sur
!!$                         WRITE(unit=out,fmt='(f12.3,4f12.6)',iostat=ios) &
!!$                              & loc_t,                                   &
!!$                              & loc_sig_sur,                             &
!!$                              & loc_sig_ben,                             &
!!$                              & loc_sig_aby,                             &
!!$                              & loc_sig_shf
                         end if
                      else
                         WRITE(unit=out,fmt='(f12.3,2f12.6)',iostat=ios) &
                              & loc_t,                                   &
                              & loc_sig_sur,                             &
                              & loc_sig_ben
                      end if
                   CASE (ic_conc_CO2,ic_conc_HCO3,ic_conc_CO3)
                      if (ctrl_save_basic_proxies .AND. ocn_select(io_DIC_13C)) then
                         WRITE(unit=out,fmt='(f12.3,2f12.6)',iostat=ios) &
                              & loc_t,                                   &
                              & loc_sig_sur,                              &
                              & fun_calc_isotope_delta &
                              & (loc_sig_sur,loc_carbisor(ic - 1)*loc_sig_sur,const_standards(11),.FALSE.,const_nulliso)
                      else
                         WRITE(unit=out,fmt='(f12.3,f12.6)',iostat=ios) &
                              & loc_t,                                   &
                              & loc_sig_sur
                      end if
                   CASE (ic_fug_CO2,ic_RF0)
                      WRITE(unit=out,fmt='(f12.3,f12.6)',iostat=ios) &
                           & loc_t,                                   &
                           & loc_sig_sur
                   end SELECT
                   call check_iostat(ios,__LINE__,__FILE__)
                   CLOSE(unit=out,iostat=ios)
                   call check_iostat(ios,__LINE__,__FILE__)
                end SELECT
             end if
          END DO
       end if
    end if
    ! ---------------------------------------------------------------- ! 
    ! Fe diagnostics
    ! ---------------------------------------------------------------- !
    IF (ctrl_save_basic_geochemistry) THEN
       IF (ocn_select(io_Fe) .OR. ocn_select(io_TDFe)) THEN
          ! total Fe inventory
          loc_filename=fun_data_timeseries_filename( &
               & loc_t,par_outdir_name,'timeseries','iron_Fe_tot',string_results_ext)
          If (ocn_select(io_TDFe)) then
             loc_sig = int_ocn_sig(io_TDFe)/int_t_sig
             loc_sig_opn = int_ocn_opn_sig(io_TDFe)/int_t_sig
             loc_sig_ben = int_ocn_ben_sig(io_TDFe)/int_t_sig
             loc_sig_sur = int_ocn_sur_sig(io_TDFe)/int_t_sig
          elseif (ocn_select(io_Fe2) .AND. ocn_select(io_Fe)) then
             loc_sig = (int_ocn_sig(io_Fe2) + int_ocn_sig(io_Fe))/int_t_sig
             loc_sig_opn = (int_ocn_opn_sig(io_Fe2) + int_ocn_opn_sig(io_Fe))/int_t_sig
             loc_sig_ben = (int_ocn_ben_sig(io_Fe2) + int_ocn_ben_sig(io_Fe))/int_t_sig
             loc_sig_sur = (int_ocn_sur_sig(io_Fe2) + int_ocn_sur_sig(io_Fe))/int_t_sig
          elseif (ocn_select(io_Fe) .AND. ocn_select(io_FeL)) then
             loc_sig = (int_ocn_sig(io_Fe) + int_ocn_sig(io_FeL))/int_t_sig
             loc_sig_opn = (int_ocn_opn_sig(io_Fe) + int_ocn_opn_sig(io_FeL))/int_t_sig
             loc_sig_ben = (int_ocn_ben_sig(io_Fe) + int_ocn_ben_sig(io_FeL))/int_t_sig
             loc_sig_sur = (int_ocn_sur_sig(io_Fe) + int_ocn_sur_sig(io_FeL))/int_t_sig
          end if
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          WRITE(unit=out,fmt='(f12.3,e20.12,4e14.6)',iostat=ios) &
               & loc_t,                                          &
               & loc_ocn_tot_M*loc_sig,                          &
               & loc_sig,                                        &
               & loc_sig_opn,                                    &
               & loc_sig_ben,                                    &
               & loc_sig_sur
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          ! aeolian Fe diagnostics
          loc_filename=fun_data_timeseries_filename( &
               & loc_t,par_outdir_name,'timeseries','iron_det_Fe_tot',string_results_ext)
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          WRITE(unit=out,fmt='(f12.3,e12.4)',iostat=ios) &
               & loc_t, &
               & (int_misc_det_Fe_tot_sig/int_t_sig)
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          loc_filename=fun_data_timeseries_filename( &
               & loc_t,par_outdir_name,'timeseries','iron_det_Fe_dis',string_results_ext)
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          WRITE(unit=out,fmt='(f12.3,e12.4)',iostat=ios) &
               & loc_t, &
               & (int_misc_det_Fe_dis_sig/int_t_sig)
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          if (int_misc_det_Fe_tot_sig > const_real_nullsmall) then
             loc_sig = 100.0*int_misc_det_Fe_dis_sig/int_misc_det_Fe_tot_sig
          else
             loc_sig = 0.0
          end if
          loc_filename=fun_data_timeseries_filename( &
               & loc_t,par_outdir_name,'timeseries','iron_det_Fe_sol',string_results_ext)
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          WRITE(unit=out,fmt='(f12.3,f9.3)',iostat=ios) &
               & loc_t, &
               & loc_sig
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
       end IF
    end if
    ! ---------------------------------------------------------------- !
    ! export flux
    ! ---------------------------------------------------------------- !
    ! NOTE: write data both as mole and mass flux
    IF (ctrl_save_basic_biologicalpump) THEN
       DO l=1,n_l_sed
          is = conv_iselected_is(l)
          loc_filename=fun_data_timeseries_filename( &
               & dum_t,par_outdir_name,'timeseries','biop_fexport_'//TRIM(string_sed(is)),string_results_ext &
               & )
          SELECT CASE (sed_type(is))
          CASE (par_sed_type_bio,par_sed_type_abio,par_sed_type_POM,par_sed_type_CaCO3,par_sed_type_opal,par_sed_type_det, &
               & par_sed_type_scavenged)
             loc_sig = int_fexport_sig(is)/int_t_sig
             call check_unit(out,__LINE__,__FILE__)
             OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             WRITE(unit=out,fmt='(f12.3,2e15.7,f9.3)',iostat=ios) &
                  & loc_t, &
                  & loc_sig, &
                  & loc_sig/loc_ocn_tot_A, &
                  & int_fracdom_sig(is)/int_t_sig
             call check_iostat(ios,__LINE__,__FILE__)
             CLOSE(unit=out,iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
          CASE (par_sed_type_age)
             if (int_fexport_sig(sed_dep(is)) > const_real_nullsmall) then
                loc_sig = int_fexport_sig(is)/int_t_sig
             else
                loc_sig = 0.0
             end if
             call check_unit(out,__LINE__,__FILE__)
             OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             WRITE(unit=out,fmt='(f12.3,e15.7)',iostat=ios) &
                  & loc_t, &
                  & loc_sig
             call check_iostat(ios,__LINE__,__FILE__)
             CLOSE(unit=out,iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
          case (n_itype_min:n_itype_max)
             IF (ctrl_save_basic_proxies) THEN
                loc_tot  = int_fexport_sig(sed_dep(is))/int_t_sig
                loc_frac = int_fexport_sig(is)/int_t_sig
                loc_standard = const_standards(sed_type(is))
                loc_sig = fun_calc_isotope_delta(loc_tot,loc_frac,loc_standard,.FALSE.,const_nulliso)
                call check_unit(out,__LINE__,__FILE__)
                OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
                WRITE(unit=out,fmt='(f12.3,e15.7,f14.3)',iostat=ios) &
                     & loc_t, &
                     & loc_frac, &
                     & loc_sig
                call check_iostat(ios,__LINE__,__FILE__)
                CLOSE(unit=out,iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
             end if
          end SELECT
       END DO
    end if
    ! ---------------------------------------------------------------- !
    ! export rain ratios
    ! ---------------------------------------------------------------- ! 
    IF (ctrl_save_basic_biologicalpump) THEN
       if (sed_select(is_POC) .AND. sed_select(is_CaCO3)) then
          loc_filename=fun_data_timeseries_filename( &
               & dum_t,par_outdir_name,'timeseries','biop_fexportratio_CaCO32POC',string_results_ext)
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          if ((int_fexport_sig(is_POC) > const_real_nullsmall) .AND. (int_fexport_sig(is_CaCO3) > const_real_nullsmall)) then
             loc_sig  = int_fexport_sig(is_CaCO3)/int_fexport_sig(is_POC)
             loc_rsig = int_fexport_sig(is_POC)/int_fexport_sig(is_CaCO3)
          else
             loc_sig  = 0.0
             loc_rsig = 0.0
          end if
          WRITE(unit=out,fmt='(f12.3,2f12.6)',iostat=ios) loc_t,loc_sig,loc_rsig
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
       end if
       if (sed_select(is_POC) .AND. sed_select(is_opal)) then
          loc_filename=fun_data_timeseries_filename( &
               & dum_t,par_outdir_name,'timeseries','biop_fexportratio_opal2POC',string_results_ext)
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          if ((int_fexport_sig(is_POC) > const_real_nullsmall) .AND. (int_fexport_sig(is_opal) > const_real_nullsmall)) then
             loc_sig  = int_fexport_sig(is_opal)/int_fexport_sig(is_POC)
             loc_rsig = int_fexport_sig(is_POC)/int_fexport_sig(is_opal)
          else
             loc_sig  = 0.0
             loc_rsig = 0.0
          end if
          WRITE(unit=out,fmt='(f12.3,2f12.6)',iostat=ios) loc_t,loc_sig,loc_rsig
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
       end if
       if (sed_select(is_POC) .AND. sed_select(is_POP)) then
          loc_filename=fun_data_timeseries_filename( &
               & dum_t,par_outdir_name,'timeseries','biop_fexportratio_POP2POC',string_results_ext)
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          if ((int_fexport_sig(is_POC) > const_real_nullsmall) .AND. (int_fexport_sig(is_POP) > const_real_nullsmall)) then
             loc_sig  = 1.0E3*int_fexport_sig(is_POP)/int_fexport_sig(is_POC)
             loc_rsig = int_fexport_sig(is_POC)/int_fexport_sig(is_POP)
          else
             loc_sig  = 0.0
             loc_rsig = 0.0
          end if
          WRITE(unit=out,fmt='(f12.3,2f12.6)',iostat=ios) loc_t,loc_sig,loc_rsig
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
       end if
       if (sed_select(is_POC) .AND. sed_select(is_POFe)) then
          loc_filename=fun_data_timeseries_filename( &
               & dum_t,par_outdir_name,'timeseries','biop_fexportratio_POFe2POC',string_results_ext)
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          if ((int_fexport_sig(is_POC) > const_real_nullsmall) .AND. (int_fexport_sig(is_POFe) > const_real_nullsmall)) then
             loc_sig  = 1.0E6*int_fexport_sig(is_POFe)/int_fexport_sig(is_POC)
             loc_rsig = int_fexport_sig(is_POC)/int_fexport_sig(is_POFe)
          else
             loc_sig  = 0.0
             loc_rsig = 0.0
          end if
          WRITE(unit=out,fmt='(f12.3,2f12.6)',iostat=ios) loc_t,loc_sig,loc_rsig
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
       end if
       ! ---------------------------------------------------------------- ! rain ratio export diagnostics
       IF (par_bio_POC_CaCO3_target > const_real_nullsmall) THEN
          loc_filename=fun_data_timeseries_filename(loc_t, &
               & par_outdir_name,'timeseries','biop_fexportparam_POC2CaCO3',string_results_ext)
          loc_sig = int_diag_bio_red_POC_CaCO3/int_t_sig
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          WRITE(unit=out,fmt='(f12.3,f12.7)',iostat=ios) &
               & loc_t,                                  &
               & loc_sig
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
       end if
    END IF
    ! ---------------------------------------------------------------- !
    ! advanged biological pump
    ! ---------------------------------------------------------------- !
    if (ctrl_save_advanced_biologicalpump) then
       ! ------------------------------------------------------------- ! DINex
       if (ocn_select(io_NO3) .AND. ocn_select(io_NH4)) then
          loc_filename=fun_data_timeseries_filename( &
               & loc_t,par_outdir_name,'timeseries','biop_bio_DINex',string_results_ext &
               & )
          loc_sig = ((int_ocn_sig(io_NO3)+int_ocn_sig(io_NH4))-(par_bio_red_POP_PON*int_ocn_sig(io_PO4)))/int_t_sig
          loc_sig_sur = ((int_ocn_sur_sig(io_NO3)+int_ocn_sur_sig(io_NH4))-(par_bio_red_POP_PON*int_ocn_sur_sig(io_PO4)))/int_t_sig
          loc_sig_ben = ((int_ocn_ben_sig(io_NO3)+int_ocn_ben_sig(io_NH4))-(par_bio_red_POP_PON*int_ocn_ben_sig(io_PO4)))/int_t_sig
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          WRITE(unit=out,fmt='(f12.3,3e15.7)',iostat=ios) &
               & loc_t,                                   &
               & loc_sig,                                 &
               & loc_sig_sur,                             &
               & loc_sig_ben
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
       end if
       ! ------------------------------------------------------------- ! biological diagnostics
       DO ib=1,n_diag_bio
          loc_sig     = int_diag_bio_sig(ib)/int_t_sig
          loc_sigNORM = int_diag_bioNORM_sig(ib)/int_t_sig
          loc_filename=fun_data_timeseries_filename(loc_t, &
               & par_outdir_name,'timeseries_biop_bio',trim(string_diag_bio(ib)),string_results_ext)
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          SELECT CASE (ib)
          CASE (idiag_bio_dPO4,idiag_bio_dPO4_1,idiag_bio_dPO4_2,idiag_bio_N2fixation,idiag_bio_NH4assim)
             WRITE(unit=out,fmt='(f16.3,e15.6)',iostat=ios) &
                  & loc_t,                        &
                  & loc_ocn_tot_M_sur*loc_sig
          CASE (idiag_bio_CaCO3toPOC_nsp,idiag_bio_opaltoPOC_sp,idiag_bio_fspPOC)
             ! correct for the number of sub-slices to create an average
             WRITE(unit=out,fmt='(f16.3,e15.6,e15.6)',iostat=ios) &
                  & loc_t,                                        &
                  & loc_sig/real(int_t_sig_count),                &
                  & loc_sigNORM/real(int_t_sig_count)
          CASE (idiag_bio_DOMfrac,idiag_bio_DOMlifetime)
             WRITE(unit=out,fmt='(f16.3,e15.6,e15.6)',iostat=ios) &
                  & loc_t,                                        &
                  & loc_sig,                                      &
                  & loc_sigNORM
          case default
             WRITE(unit=out,fmt='(f16.3,e15.6,e15.6)',iostat=ios) &
                  & loc_t,                                        &
                  & loc_sig,                                      &
                  & loc_sigNORM
          end select
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
       end DO
    end if
    ! ---------------------------------------------------------------- !
    ! ocn->atm flux
    ! ---------------------------------------------------------------- ! 
    ! NOTE: write data both as the total flux, and as the equivalent mean flux density
    ! NOTE: a positive value of the array represents net ocean to atmosphere transfer
    IF (ctrl_save_hidden_interfacefluxes) THEN
       DO l=3,n_l_atm
          ia = conv_iselected_ia(l)
          loc_filename=fun_data_timeseries_filename( &
               & dum_t,par_outdir_name,'timeseries','interf_focn2atm_'//TRIM(string_atm(ia)),string_results_ext &
               & )
          SELECT CASE (atm_type(ia))
          CASE (0,1)
             loc_sig = int_diag_airsea_sig(ia)/int_t_sig
             call check_unit(out,__LINE__,__FILE__)
             OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             WRITE(unit=out,fmt='(f12.3,e15.7,f12.3)',iostat=ios) &
                  & loc_t, &
                  & loc_sig, &
                  & loc_sig/loc_ocn_tot_A
             call check_iostat(ios,__LINE__,__FILE__)
             CLOSE(unit=out,iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
          case (n_itype_min:n_itype_max)
             IF (ctrl_save_basic_proxies) THEN
                loc_tot  = int_diag_airsea_sig(atm_dep(ia))/int_t_sig
                loc_frac = int_diag_airsea_sig(ia)/int_t_sig
                loc_standard = const_standards(atm_type(ia))
                loc_sig = fun_calc_isotope_delta(loc_tot,loc_frac,loc_standard,.TRUE.,const_nulliso)
                call check_unit(out,__LINE__,__FILE__)
                OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
                WRITE(unit=out,fmt='(f12.3,e15.7,f14.3)',iostat=ios) &
                     & loc_t, &
                     & loc_frac, &
                     & loc_sig
                call check_iostat(ios,__LINE__,__FILE__)
                CLOSE(unit=out,iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
             end if
          end SELECT
       END DO
    END IF
    ! ---------------------------------------------------------------- !
    ! ocean-sediment flux
    ! ---------------------------------------------------------------- ! 
    ! NOTE: write data both as the total flux, and as the equivalent mean flux density
    ! NOTE: the surface ocean area is used as a proxy for the ocean bottom area
    ! NOTE: interf_focn2sed in units of: mol per integration interval (int_t_sig)
    IF (flag_sedgem .AND. ctrl_save_hidden_interfacefluxes) THEN
       DO l=1,n_l_sed
          is = conv_iselected_is(l)
          loc_filename=fun_data_timeseries_filename( &
               & dum_t,par_outdir_name,'timeseries','interf_focn2sed_'//TRIM(string_sed(is)),string_results_ext &
               & )
          loc_standard = const_standards(sed_type(is))
          ! calculate values to be written out
          SELECT CASE (sed_type(is))
          case (n_itype_min:n_itype_max)
             loc_sig_ben  = fun_calc_isotope_delta(int_focnsed_ben_sig(sed_dep(is)),int_focnsed_ben_sig(is), &
                  & loc_standard,.FALSE.,const_nulliso)
             loc_sig_aby  = fun_calc_isotope_delta(int_focnsed_aby_sig(sed_dep(is)),int_focnsed_aby_sig(is), &
                  & loc_standard,.FALSE.,const_nulliso)
             loc_sig_shf  = fun_calc_isotope_delta(int_focnsed_shf_sig(sed_dep(is)),int_focnsed_shf_sig(is), &
                  & loc_standard,.FALSE.,const_nulliso)
          CASE (par_sed_type_bio,par_sed_type_abio,par_sed_type_POM,par_sed_type_CaCO3,par_sed_type_opal,par_sed_type_det, &
               & par_sed_type_scavenged,par_sed_type_age)
             loc_sig_ben = int_focnsed_ben_sig(is)/int_t_sig
             loc_sig_aby = int_focnsed_aby_sig(is)/int_t_sig
             loc_sig_shf = int_focnsed_shf_sig(is)/int_t_sig
          END SELECT
          ! write data
          SELECT CASE (sed_type(is))
          case (n_itype_min:n_itype_max)
             IF (ctrl_save_basic_proxies) THEN
                call check_unit(out,__LINE__,__FILE__)
                OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
                if (par_data_save_aby_Dmin > const_real_nullsmall) then
                   WRITE(unit=out,fmt='(f12.3,3f12.6)',iostat=ios) &
                        & loc_t, &
                        & loc_sig_ben, &
                        & loc_sig_aby, &
                        & loc_sig_shf
                else
                   WRITE(unit=out,fmt='(f12.3,f12.6)',iostat=ios) &
                        & loc_t, &
                        & loc_sig_ben
                end if
                call check_iostat(ios,__LINE__,__FILE__)
                CLOSE(unit=out,iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
             end if
          CASE (par_sed_type_bio,par_sed_type_abio,par_sed_type_POM,par_sed_type_CaCO3,par_sed_type_opal,par_sed_type_det, &
               & par_sed_type_scavenged,par_sed_type_age)
             call check_unit(out,__LINE__,__FILE__)
             OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             if (par_data_save_aby_Dmin > const_real_nullsmall) then
                WRITE(unit=out,fmt='(f12.3,3e14.6)',iostat=ios) &
                     & loc_t, &
                     & loc_sig_ben, &
                     & loc_sig_aby, &
                     & loc_sig_shf
             else
                WRITE(unit=out,fmt='(f12.3,e14.6)',iostat=ios) &
                     & loc_t, &
                     & loc_sig_ben
             end if
             call check_iostat(ios,__LINE__,__FILE__)
             CLOSE(unit=out,iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
          end select
       END DO
    END IF
    ! ---------------------------------------------------------------- !
    ! sediment->ocean flux
    ! ---------------------------------------------------------------- ! 
    ! NOTE: write data both as the total flux, and as the equivalent mean flux density
    ! NOTE: the surface ocean area is used as a proxy for the ocean bottom area
    ! NOTE: interf_focn2sed in units of: mol per integration interval (int_t_sig)
    IF (flag_sedgem .AND. ctrl_save_hidden_interfacefluxes) THEN
       DO l=1,n_l_ocn
          io = conv_iselected_io(l)
          loc_filename=fun_data_timeseries_filename( &
               & dum_t,par_outdir_name,'timeseries','interf_fsed2ocn_'//TRIM(string_ocn(io)),string_results_ext &
               & )
          loc_standard = const_standards(ocn_type(io))
          ! calculate values to be written out
          SELECT CASE (ocn_type(io))
          CASE (1)
             loc_sig_ben = int_fsedocn_ben_sig(io)/int_t_sig
             loc_sig_aby = int_fsedocn_aby_sig(io)/int_t_sig
             loc_sig_shf = int_fsedocn_shf_sig(io)/int_t_sig
          case (n_itype_min:n_itype_max)
             loc_sig_ben  = fun_calc_isotope_delta(int_fsedocn_ben_sig(ocn_dep(io)),int_fsedocn_ben_sig(io), &
                  & loc_standard,.FALSE.,const_nulliso)
             loc_sig_aby  = fun_calc_isotope_delta(int_fsedocn_aby_sig(ocn_dep(io)),int_fsedocn_aby_sig(io), &
                  & loc_standard,.FALSE.,const_nulliso)
             loc_sig_shf  = fun_calc_isotope_delta(int_fsedocn_shf_sig(ocn_dep(io)),int_fsedocn_shf_sig(io), &
                  & loc_standard,.FALSE.,const_nulliso)
          END SELECT
          ! write data
          SELECT CASE (ocn_type(io))
          CASE (1)
             call check_unit(out,__LINE__,__FILE__)
             OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             if (par_data_save_aby_Dmin > const_real_nullsmall) then
                WRITE(unit=out,fmt='(f12.3,3e14.6)',iostat=ios) &
                     & loc_t, &
                     & loc_sig_ben, &
                     & loc_sig_aby, &
                     & loc_sig_shf
             else
                WRITE(unit=out,fmt='(f12.3,e14.6)',iostat=ios) &
                     & loc_t, &
                     & loc_sig_ben
             end if
             call check_iostat(ios,__LINE__,__FILE__)
             CLOSE(unit=out,iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
          case (n_itype_min:n_itype_max)
             IF (ctrl_save_basic_proxies) THEN
                call check_unit(out,__LINE__,__FILE__)
                OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
                if (par_data_save_aby_Dmin > const_real_nullsmall) then
                   WRITE(unit=out,fmt='(f12.3,3f12.6)',iostat=ios) &
                        & loc_t, &
                        & loc_sig_ben, &
                        & loc_sig_aby, &
                        & loc_sig_shf
                else
                   WRITE(unit=out,fmt='(f12.3,f12.6)',iostat=ios) &
                        & loc_t, &
                        & loc_sig_ben
                end if
                call check_iostat(ios,__LINE__,__FILE__)
                CLOSE(unit=out,iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
             end if
          end select
       END DO
    END IF
    ! ---------------------------------------------------------------- !
    ! estimted sediment burial fluxes
    ! ---------------------------------------------------------------- ! 
    ! NOTE: count as primary reservoir exchange and include with ctrl_save_basic_reservoirs
    ! NOTE: write data both as the total flux, and as the equivalent mean flux density
    ! NOTE: the surface ocean area is used as a proxy for the ocean bottom area
    IF (flag_sedgem .AND. ctrl_save_basic_reservoirs) THEN
       ! estimated CaCO3 burial
       if (ocn_select(io_Ca) .AND. sed_select(is_CaCO3)) then
          loc_filename=fun_data_timeseries_filename( &
               & dum_t,par_outdir_name,'timeseries','geo_fburial_CaCO3',string_results_ext)
          loc_sig = (int_focnsed_sig(is_CaCO3) - int_fsedocn_sig(io_Ca))/int_t_sig
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          WRITE(unit=out,fmt='(f12.3,2e15.7)',iostat=ios) &
               & loc_t, &
               & loc_sig, &
               & loc_sig/loc_ocn_tot_A
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
       end if
       ! estimated POC burial (correct for CaCO3 dissolution contribution to DIC flux)
       if (ocn_select(io_DIC) .AND. ocn_select(io_Ca) .AND. sed_select(is_POC)) then
          loc_filename=fun_data_timeseries_filename( &
               & dum_t,par_outdir_name,'timeseries','geo_fburial_POC',string_results_ext)
          loc_sig = (int_focnsed_sig(is_POC) - (int_fsedocn_sig(io_DIC) - int_fsedocn_sig(io_Ca)))/int_t_sig
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          WRITE(unit=out,fmt='(f12.3,2e15.7)',iostat=ios) &
               & loc_t, &
               & loc_sig, &
               & loc_sig/loc_ocn_tot_A
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
       end if
       ! estimated POP burial
       if (ocn_select(io_PO4) .AND. sed_select(is_POP)) then
          loc_filename=fun_data_timeseries_filename( &
               & dum_t,par_outdir_name,'timeseries','geo_fburial_POP',string_results_ext)
          loc_sig = (int_focnsed_sig(is_POP) - int_fsedocn_sig(io_PO4))/int_t_sig
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          WRITE(unit=out,fmt='(f12.3,2e15.7)',iostat=ios) &
               & loc_t, &
               & loc_sig, &
               & loc_sig/loc_ocn_tot_A
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
       end if
    end if
    ! ---------------------------------------------------------------- !
    ! estimated weathering fluxes
    ! ---------------------------------------------------------------- ! 
    ! NOTE: count as primary reservoir exchange and include with ctrl_save_basic_reservoirs
    ! NOTE: write data only as the total flux
    ! NOTE: weathering can be partitioned only if the Si tracer is selcted
    !       AND rg_par_weather_CaSiO3_fracSi=1.0 (whose value is not known to BIOGEM ...)
    ! mass balance calculations:
    ! (1) silicate weathering:
    !     FSiO3  = FSi
    ! (2) carbonate weathering:
    !     FCaCO3 = FCa - x*FSi, where x == the fraction of Ca in silicates
    !     FMg = (1-x)*FSi => 1-x = FMg/FSi => x = 1-FMg/FSi
    !     => FCaCO3 = FCa - (1-FMg/FSi)*FSi
    !     OR, FCa+FMg - FSi
    ! NOTE: assume that Mg is only from silicates
    ! (3) kerogen weathering:
    !     FDIC = FCorg + 2*FCaCO3 + 2*FSi
    !     => FCorg = FDIC - 2*FCaCO3 - 2*FSi
    !     OR, FDIC - 2*(Ca+Mg)
    !     NOTE: for kerogen weathering, assume that DIC associated with silicates and carbonates = 2.0*(Ca+Mg)
    !           BUT, this is only valid if rg_opt_short_circuit_atm=.false. (whose value is not known to BIOGEM ...)
    ! (4) net carbon flux:
    !     DIC (from CaCO3 and Corg) minus CaCO3 burial minus Corg burial
    !     so a negative net flux indicates sinks > sources (but not accounting for volcanic emissions)
    IF (flag_rokgem .AND. ctrl_save_basic_reservoirs) THEN
       IF (ocn_select(io_DIC) .AND. ocn_select(io_Ca) .AND. ocn_select(io_SiO2)) THEN
          ! (1) silicate weathering
          loc_filename=fun_data_timeseries_filename(loc_t, &
               & par_outdir_name,'timeseries','geo_fweather_silicate',string_results_ext &
               & )
          loc_tot = int_diag_weather_sig(io_SiO2)/int_t_sig
          OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
          WRITE(unit=out,fmt='(f12.3,e15.7)',iostat=ios) &
               & loc_t,                                  &
               & loc_tot
          CLOSE(unit=out,iostat=ios)
          ! (2) carbonate weathering
          loc_filename=fun_data_timeseries_filename(loc_t, &
               & par_outdir_name,'timeseries','geo_fweather_carbonate',string_results_ext &
               & )
          IF (ocn_select(io_Mg)) THEN
             loc_tot = ((int_diag_weather_sig(io_Ca)+int_diag_weather_sig(io_Mg)) - int_diag_weather_sig(io_SiO2))/int_t_sig
          else
             loc_tot = (int_diag_weather_sig(io_Ca) - int_diag_weather_sig(io_SiO2))/int_t_sig
          end if
          OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
          WRITE(unit=out,fmt='(f12.3,e15.7)',iostat=ios) &
               & loc_t,                                  &
               & loc_tot
          CLOSE(unit=out,iostat=ios)
          ! (3) kerogen weathering
          loc_filename=fun_data_timeseries_filename(loc_t, &
               & par_outdir_name,'timeseries','geo_fweather_kerogen',string_results_ext &
               & )
          IF (ocn_select(io_Mg)) THEN
             loc_tot = (int_diag_weather_sig(io_DIC) - 2.0*(int_diag_weather_sig(io_Ca)+int_diag_weather_sig(io_Mg)))/int_t_sig
          else
             loc_tot = (int_diag_weather_sig(io_DIC) - 2.0*int_diag_weather_sig(io_Ca))/int_t_sig
          end if
          OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
          WRITE(unit=out,fmt='(f12.3,e15.7)',iostat=ios) &
               & loc_t,                                  &
               & loc_tot
          CLOSE(unit=out,iostat=ios)  
          ! (4) diagnosed volcanic outgassing (at steady state) or imbalance (including outgassing)          
          loc_filename=fun_data_timeseries_filename(loc_t, &
               & par_outdir_name,'timeseries','geo_fweather_CO2ex',string_results_ext &
               & )
          IF (ocn_select(io_Mg)) THEN
             loc_tot = ((int_diag_weather_sig(io_Ca)+int_diag_weather_sig(io_Mg)) - int_diag_weather_sig(io_SiO2)) +  &
                  & (int_diag_weather_sig(io_DIC) - 2.0*(int_diag_weather_sig(io_Ca)+int_diag_weather_sig(io_Mg))) - &
                  & (int_focnsed_sig(is_CaCO3) - int_fsedocn_sig(io_Ca)) - &
                  & (int_focnsed_sig(is_POC) - (int_fsedocn_sig(io_DIC) - int_fsedocn_sig(io_Ca)))
          else
             loc_tot = (int_diag_weather_sig(io_Ca) - int_diag_weather_sig(io_SiO2)) +  &
                  & (int_diag_weather_sig(io_DIC) - 2.0*int_diag_weather_sig(io_Ca)) - &
                  & (int_focnsed_sig(is_CaCO3) - int_fsedocn_sig(io_Ca)) - &
                  & (int_focnsed_sig(is_POC) - (int_fsedocn_sig(io_DIC) - int_fsedocn_sig(io_Ca)))
          end if
          loc_tot = loc_tot/int_t_sig ! remember to scale with int_t_sig
          OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
          WRITE(unit=out,fmt='(f12.3,e15.7)',iostat=ios) &
               & loc_t,                                  &
               & loc_tot
          CLOSE(unit=out,iostat=ios)    
       end IF
    end if
    ! ---------------------------------------------------------------- !
    ! weathering solute fluxes
    ! ---------------------------------------------------------------- !
    IF (flag_rokgem .AND. ctrl_save_hidden_interfacefluxes) THEN
       DO l=1,n_l_ocn
          io = conv_iselected_io(l)
          loc_filename=fun_data_timeseries_filename(dum_t, &
               & par_outdir_name,'timeseries_interf_frok2ocn',TRIM(string_ocn(io)),string_results_ext)
          SELECT CASE (ocn_type(io))
          CASE (1)
             loc_sig = int_diag_weather_sig(io)/int_t_sig
             call check_unit(out,__LINE__,__FILE__)
             OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             WRITE(unit=out,fmt='(f12.3,e15.7)',iostat=ios) &
                  & loc_t,                                  &
                  & loc_sig
             call check_iostat(ios,__LINE__,__FILE__)
             CLOSE(unit=out,iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
          case (n_itype_min:n_itype_max)
             IF (ctrl_save_basic_proxies) THEN
                loc_tot      = int_diag_weather_sig(ocn_dep(io))/int_t_sig
                loc_frac     = int_diag_weather_sig(io)/int_t_sig
                loc_standard = const_standards(ocn_type(io))
                loc_sig      = fun_calc_isotope_delta(loc_tot,loc_frac,loc_standard,.FALSE.,const_nulliso)
                call check_unit(out,__LINE__,__FILE__)
                OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
                WRITE(unit=out,fmt='(f12.3,e15.7,f12.3)',iostat=ios) &
                     & loc_t,                                        &
                     & loc_frac,                       &
                     & loc_sig
                call check_iostat(ios,__LINE__,__FILE__)
                CLOSE(unit=out,iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
             end if
          END SELECT
       END DO
    end if
    ! ---------------------------------------------------------------- !
    ! preformed tracers
    ! ---------------------------------------------------------------- !
    IF (ctrl_save_hidden_preformedtracers) THEN
       ! ---------------------------------------------------------------- ! 
       ! ---------------------------------------------------------------- ! preformed tracers
       ! REMINDER:
       ! io_col0 = pre_DIC
       ! io_col1 = pre_ALK
       ! io_col2 = pre_O2
       ! io_col3 = pre_PO4
       ! io_col4 = pre_NO3
       ! io_col5 = pre_Fe
       ! io_col6 = pre_SiO2
       ! io_col7 = pre_d13C
       ! io_col8 = pre_d14C OR pre_Csoft_d13C
       ! io_col9 = pre_Csoft! 
       do io=io_col0,io_col9
          if (ocn_select(io)) then
             loc_save = .false.
             select case (io)
             CASE (io_col0)
                if (ocn_select(io_DIC)) then
                   loc_save = .true.
                   loc_filename=fun_data_timeseries_filename( &
                        & loc_t,par_outdir_name,'timeseries','preformed_DIC',string_results_ext &
                        & )
                end if
             CASE (io_col1)
                if (ocn_select(io_ALK)) then
                   loc_save = .true.
                   loc_filename=fun_data_timeseries_filename( &
                        & loc_t,par_outdir_name,'timeseries','preformed_ALK',string_results_ext &
                        & )
                end if
             CASE (io_col2)
                if (ocn_select(io_O2)) then
                   loc_save = .true.
                   loc_filename=fun_data_timeseries_filename( &
                        & loc_t,par_outdir_name,'timeseries','preformed_O2',string_results_ext &
                        & )
                end if
             CASE (io_col3)
                if (ocn_select(io_PO4)) then
                   loc_save = .true.
                   loc_filename=fun_data_timeseries_filename( &
                        & loc_t,par_outdir_name,'timeseries','preformed_PO4',string_results_ext &
                        & )
                end if
             CASE (io_col4)
                if (ocn_select(io_NO3)) then
                   loc_save = .true.
                   loc_filename=fun_data_timeseries_filename( &
                        & loc_t,par_outdir_name,'timeseries','preformed_NO3',string_results_ext &
                        & )
                end if
             CASE (io_col5)
                if (ocn_select(io_Fe) .OR. ocn_select(io_TDFe)) then
                   loc_save = .true.
                   loc_filename=fun_data_timeseries_filename( &
                        & loc_t,par_outdir_name,'timeseries','preformed_Fe',string_results_ext &
                        & )
                end if
             CASE (io_col6)
                if (ocn_select(io_SiO2)) then
                   loc_save = .true.
                   loc_filename=fun_data_timeseries_filename( &
                        & loc_t,par_outdir_name,'timeseries','preformed_SiO2',string_results_ext &
                        & )
                end if
             CASE (io_col7)
                if (ocn_select(io_DIC_13C)) then
                   loc_save = .true.
                   loc_filename=fun_data_timeseries_filename( &
                        & loc_t,par_outdir_name,'timeseries','preformed_d13C',string_results_ext &
                        & )
                end if
             CASE (io_col8)
                if (ocn_select(io_DIC_14C)) then
                   loc_save = .true.
                   loc_filename=fun_data_timeseries_filename( &
                        & loc_t,par_outdir_name,'timeseries','preformed_d14C',string_results_ext &
                        & )
                else
                   loc_save = .true.
                   loc_filename=fun_data_timeseries_filename( &
                        & loc_t,par_outdir_name,'timeseries','preformed_Csoft_d13C',string_results_ext &
                        & )
                   if ((.NOT. ctrl_bio_remin_redox_save) .OR. (.NOT. ocn_select(io_col9))) loc_save = .false.
                end if
             CASE (io_col9)
                if (ocn_select(io_DIC)) then
                   loc_save = .true.
                   loc_filename=fun_data_timeseries_filename( &
                        & loc_t,par_outdir_name,'timeseries','preformed_Csoft',string_results_ext &
                        & )
                   if (.NOT. ctrl_bio_remin_redox_save) loc_save = .false.
                end if
             end select
             !
             if (loc_save) then
                select case (io)
                CASE (io_col0,io_col1,io_col2,io_col3,io_col4,io_col5,io_col6,io_col9)
                   loc_sig = int_ocn_sig(io)/int_t_sig
                   call check_unit(out,__LINE__,__FILE__)
                   OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
                   call check_iostat(ios,__LINE__,__FILE__)
                   WRITE(unit=out,fmt='(f12.3,2e15.7)',iostat=ios) &
                        & loc_t,                                   &
                        & loc_ocn_tot_M*loc_sig,                   &
                        & loc_sig
                   call check_iostat(ios,__LINE__,__FILE__)
                CASE (io_col7)
                   if (ocn_select(io_col0)) then 
                      loc_tot  = int_ocn_sig(io_col0)/int_t_sig
                      loc_frac = int_ocn_sig(io_col7)/int_t_sig
                      loc_standard = const_standards(ocn_type(io_DIC_13C))
                      loc_sig = fun_calc_isotope_delta(loc_tot,loc_frac,loc_standard,.FALSE.,const_nulliso)
                      call check_unit(out,__LINE__,__FILE__)
                      OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
                      call check_iostat(ios,__LINE__,__FILE__)
                      WRITE(unit=out,fmt='(f12.3,e15.7,f12.3)',iostat=ios) &
                           & loc_t, &
                           & loc_ocn_tot_M*loc_frac, &
                           & loc_sig
                      call check_iostat(ios,__LINE__,__FILE__)
                   end if
                CASE (io_col8)
                   if (ocn_select(io_col9) .AND. (.NOT. ocn_select(io_DIC_14C))) then
                      loc_tot  = int_ocn_sig(io_col9)/int_t_sig
                      loc_frac = int_ocn_sig(io_col8)/int_t_sig
                      loc_standard = const_standards(ocn_type(io_DIC_13C))
                      loc_sig = fun_calc_isotope_delta(loc_tot,loc_frac,loc_standard,.FALSE.,const_nulliso)
                      call check_unit(out,__LINE__,__FILE__)
                      OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
                      call check_iostat(ios,__LINE__,__FILE__)
                      WRITE(unit=out,fmt='(f12.3,e15.7,f12.3)',iostat=ios) &
                           & loc_t, &
                           & loc_ocn_tot_M*loc_frac, &
                           & loc_sig
                      call check_iostat(ios,__LINE__,__FILE__)
                   end if
                case default
                   ! NOTHING DOING
                end select
                CLOSE(unit=out,iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
             end if
          end if
       END DO
       ! preformed metrics checks
       ! (1) Csoft + pre DIC (should be equal to DIC in the absence of CaCO3 DIC release) (io_col9 + io_col0)
       ! (2) Csoft*(P/C) + pre PO4 (should be equal to PO4) (io_col9 + io_col3)
       ! (3) -Csoft*(P/C)*(O2/P) + pre O2 (should be equal to O2) (io_col9 + io_col2)
       ! (4) Csoft d13C + pre d13C (should be equal to DIC d13C in the absence of CaCO3 DIC 13C release)
       ! (5) Csoft d13C -- contribution of d13C(DIC) that is from Csoft (rather than the d13C of remin Corg itself) 
       ! (1)
       if (ocn_select(io_col9) .AND. ocn_select(io_col0)) then
          loc_filename=fun_data_timeseries_filename( &
               & loc_t,par_outdir_name,'timeseries','preformed_CsoftPLUSpreDIC',string_results_ext &
               & )
          loc_sig = (int_ocn_sig(io_col9) + int_ocn_sig(io_col0))/int_t_sig
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          WRITE(unit=out,fmt='(f12.3,2e15.7)',iostat=ios) &
               & loc_t,                                   &
               & loc_ocn_tot_M*loc_sig,                   &
               & loc_sig
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
       end if
       ! (2)
       if (ocn_select(io_col9) .AND. ocn_select(io_col3)) then
          loc_filename=fun_data_timeseries_filename( &
               & loc_t,par_outdir_name,'timeseries','preformed_PCsoftPLUSprePO4',string_results_ext &
               & )
          loc_sig = (int_ocn_sig(io_col9)/par_bio_red_POP_POC + int_ocn_sig(io_col3))/int_t_sig
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          WRITE(unit=out,fmt='(f12.3,2e15.7)',iostat=ios) &
               & loc_t,                                   &
               & loc_ocn_tot_M*loc_sig,                   &
               & loc_sig
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
       end if
       ! (3)
       ! NOTE: remember that par_bio_red_POP_PO2 is NEGATIVE ...
       if (ocn_select(io_col9) .AND. ocn_select(io_col2)) then
          loc_filename=fun_data_timeseries_filename( &
               & loc_t,par_outdir_name,'timeseries','preformed_O2PCsoftPLUSpreO2',string_results_ext &
               & )
          loc_sig = (int_ocn_sig(io_col2) + par_bio_red_POP_PO2*int_ocn_sig(io_col9)/par_bio_red_POP_POC)/int_t_sig
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          WRITE(unit=out,fmt='(f12.3,2e15.7)',iostat=ios) &
               & loc_t,                                   &
               & loc_ocn_tot_M*loc_sig,                   &
               & loc_sig
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
       end if
       ! (4)
       if (ocn_select(io_col9) .AND. ocn_select(io_col0) .AND. ocn_select(io_col8) .AND. ocn_select(io_col7) .AND. &
            & (.NOT. ocn_select(io_DIC_14C))) then
          loc_filename=fun_data_timeseries_filename( &
               & loc_t,par_outdir_name,'timeseries','preformed_13CsoftPLUSpre13C',string_results_ext &
               & )
          loc_tot  = (int_ocn_sig(io_col9) + int_ocn_sig(io_col0))/int_t_sig
          loc_frac = (int_ocn_sig(io_col8) + int_ocn_sig(io_col7))/int_t_sig
          loc_standard = const_standards(ocn_type(io_DIC_13C))
          loc_sig = fun_calc_isotope_delta(loc_tot,loc_frac,loc_standard,.FALSE.,const_nulliso)        
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          WRITE(unit=out,fmt='(f12.3,e15.7,f12.3)',iostat=ios) &
               & loc_t,                                   &
               & loc_ocn_tot_M*loc_frac,                  &
               & loc_sig
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
       end if
       ! (5)
       ! NOTE: calculate the d13C contribution of Csoft to DIC
       if (ocn_select(io_col9) .AND. ocn_select(io_col8) .AND. &
            & (.NOT. ocn_select(io_DIC_14C))) then
          loc_filename=fun_data_timeseries_filename( &
               & loc_t,par_outdir_name,'timeseries','preformed_13Csoft',string_results_ext &
               & )
          loc_tot  = int_ocn_sig(io_col9)/int_t_sig
          loc_frac = int_ocn_sig(io_col8)/int_t_sig
          loc_standard = const_standards(ocn_type(io_DIC_13C))
          loc_sig = fun_calc_isotope_delta(loc_tot,loc_frac,loc_standard,.FALSE.,const_nulliso)
          loc_sig = loc_sig*int_ocn_sig(io_col9)/int_ocn_sig(io_DIC)
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          WRITE(unit=out,fmt='(f12.3,e15.7,f12.3)',iostat=ios) &
               & loc_t,                                   &
               & loc_ocn_tot_M*loc_frac,                  &
               & loc_sig
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
       end if
    end if
    ! ---------------------------------------------------------------- !
    ! GEOCHEMICAL DIAGNOSTICS
    ! ---------------------------------------------------------------- !
    if (ctrl_save_basic_geochemistry) then
       ! ------------------------------------------------------------- ! PRECIP
       DO id=1,n_diag_precip
          if (sed_select(is_diag_precip(id))) then
             loc_sig = int_diag_precip_sig(id)/int_t_sig
             loc_filename=fun_data_timeseries_filename(loc_t, &
                  & par_outdir_name,'timeseries_react',trim(string_diag_precip(id)),string_results_ext)
             call check_unit(out,__LINE__,__FILE__)
             OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             WRITE(unit=out,fmt='(f16.3,2e15.6)',iostat=ios) &
                  & loc_t,                        &
                  & loc_ocn_tot_M*loc_sig,        &
                  & loc_sig
             call check_iostat(ios,__LINE__,__FILE__)
             CLOSE(unit=out,iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
          end if
       end DO
       ! ------------------------------------------------------------- ! REACTION
       DO id=1,n_diag_react
          if (sed_select(is_diag_react(id))) then
             loc_sig = int_diag_react_sig(id)/int_t_sig
             loc_filename=fun_data_timeseries_filename(loc_t, &
                  & par_outdir_name,'timeseries_react',trim(string_diag_react(id)),string_results_ext)
             call check_unit(out,__LINE__,__FILE__)
             OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             WRITE(unit=out,fmt='(f16.3,2e15.6)',iostat=ios) &
                  & loc_t,                        &
                  & loc_ocn_tot_M*loc_sig,        &
                  & loc_sig
             call check_iostat(ios,__LINE__,__FILE__)
             CLOSE(unit=out,iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
          end if
       end DO
       ! ------------------------------------------------------------- ! REDOX
       If (ctrl_save_hidden_redox) then
          DO id=1,n_diag_redox_aq
             loc_sig = int_diag_redox_sig(id)/int_t_sig
             loc_filename=fun_data_timeseries_filename(loc_t, &
                  & par_outdir_name,'timeseries_react',trim(string_diag_redox(id)),string_results_ext)
             call check_unit(out,__LINE__,__FILE__)
             OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             WRITE(unit=out,fmt='(f16.3,2e15.6)',iostat=ios) &
                  & loc_t,                        &
                  & loc_ocn_tot_M*loc_sig,        &
                  & loc_sig
             call check_iostat(ios,__LINE__,__FILE__)
             CLOSE(unit=out,iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
          end DO
       end if
       ! ------------------------------------------------------------- !
    end if
    ! ---------------------------------------------------------------- !
    ! INVERSION FLUXES
    ! ---------------------------------------------------------------- !
    IF (ctrl_save_hidden_inversion) THEN
       ! ------------------------------------------------------------- ! net atmosphere flux
       ! NOTE: this is the sea-air gas exchange flux PLUS the flux associated with any forcing of the atmosphere
       DO l=3,n_l_atm
          ia = conv_iselected_ia(l)
          loc_filename=fun_data_timeseries_filename( &
               & dum_t,par_outdir_name,'timeseries','forcing_fatm_NET_'//TRIM(string_atm(ia)),string_results_ext &
               & )
          SELECT CASE (atm_type(ia))
          CASE (0,1)
             loc_sig = int_focnatm_sig(ia)/int_t_sig
             call check_unit(out,__LINE__,__FILE__)
             OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             WRITE(unit=out,fmt='(f12.3,e15.7,f12.3)',iostat=ios) &
                  & loc_t, &
                  & loc_sig, &
                  & loc_sig/loc_ocn_tot_A
             call check_iostat(ios,__LINE__,__FILE__)
             CLOSE(unit=out,iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
          case (n_itype_min:n_itype_max)
             IF (ctrl_save_basic_proxies) THEN
                loc_tot  = int_focnatm_sig(atm_dep(ia))/int_t_sig
                loc_frac = int_focnatm_sig(ia)/int_t_sig
                loc_standard = const_standards(atm_type(ia))
                loc_sig = fun_calc_isotope_delta(loc_tot,loc_frac,loc_standard,.TRUE.,const_nulliso)
                call check_unit(out,__LINE__,__FILE__)
                OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
                WRITE(unit=out,fmt='(f12.3,e15.7,f14.3)',iostat=ios) &
                     & loc_t, &
                     & loc_frac, &
                     & loc_sig
                call check_iostat(ios,__LINE__,__FILE__)
                CLOSE(unit=out,iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
             end if
          end SELECT
       END DO
       ! ------------------------------------------------------------- ! forcing flux
       ! NOTE: the original calculation was of the the flux imposed from the ocean (but not subtracted from the ocean) but less
       !       transfer from the ocean to the atm via air-sea gas exchange, i.e.
       !       loc_sig = int_focnatm_sig(ia)/int_t_sig - int_diag_airsea_sig(ia)/int_t_sig
       !       loc_tot  = int_focnatm_sig(atm_dep(ia))/int_t_sig - int_diag_airsea_sig(atm_dep(ia))/int_t_sig
       !       loc_frac = int_focnatm_sig(ia)/int_t_sig - int_diag_airsea_sig(ia)/int_t_sig
       DO l=3,n_l_atm
          ia = conv_iselected_ia(l)
          if (force_flux_atm_select(ia) .OR. force_restore_atm_select(ia)) then
             loc_filename=fun_data_timeseries_filename( &
                  & dum_t,par_outdir_name, &
                  & 'timeseries','forcing_fatm_'//TRIM(string_atm(ia)),string_results_ext &
                  & )
             SELECT CASE (atm_type(ia))
             CASE (0,1)
                loc_sig = int_diag_forcing_sig(ia)/int_t_sig
                call check_unit(out,__LINE__,__FILE__)
                OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
                WRITE(unit=out,fmt='(f12.3,e15.7,f12.3)',iostat=ios) &
                     & loc_t, &
                     & loc_sig
                call check_iostat(ios,__LINE__,__FILE__)
                CLOSE(unit=out,iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
             case (n_itype_min:n_itype_max)
                loc_tot = int_diag_forcing_sig(atm_dep(ia))/int_t_sig
                loc_frac = int_diag_forcing_sig(ia)/int_t_sig
                loc_standard = const_standards(atm_type(ia))
                loc_sig = fun_calc_isotope_delta(loc_tot,loc_frac,loc_standard,.TRUE.,const_nulliso)
                call check_unit(out,__LINE__,__FILE__)
                OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
                WRITE(unit=out,fmt='(f12.3,e15.7,f12.3)',iostat=ios) &
                     & loc_t, &
                     & loc_frac, &
                     & loc_sig
                call check_iostat(ios,__LINE__,__FILE__)
                CLOSE(unit=out,iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
             end SELECT
          end if
       END DO
       ! ------------------------------------------------------------- ! forcing flux -- atmosphere
       DO l=3,n_l_atm
          ia = conv_iselected_ia(l)
          if (force_flux_atm_select(ia)) then
             loc_filename=fun_data_timeseries_filename( &
                  & dum_t,par_outdir_name, &
                  & 'timeseries','forcing_fatm_AVE'//TRIM(string_atm(ia)),string_results_ext &
                  & )
             SELECT CASE (atm_type(ia))
             CASE (0,1)
                loc_sig = int_diag_forcing_atm_sig(ia)/int_t_sig
                call check_unit(out,__LINE__,__FILE__)
                OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
                WRITE(unit=out,fmt='(f12.3,e15.7,f12.3)',iostat=ios) &
                     & loc_t, &
                     & loc_sig
                call check_iostat(ios,__LINE__,__FILE__)
                CLOSE(unit=out,iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
             case (n_itype_min:n_itype_max)
                loc_tot = int_diag_forcing_atm_sig(atm_dep(ia))/int_t_sig
                loc_frac = int_diag_forcing_atm_sig(ia)/int_t_sig
                loc_standard = const_standards(atm_type(ia))
                loc_sig = fun_calc_isotope_delta(loc_tot,loc_frac,loc_standard,.TRUE.,const_nulliso)
                call check_unit(out,__LINE__,__FILE__)
                OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
                WRITE(unit=out,fmt='(f12.3,e15.7,f12.3)',iostat=ios) &
                     & loc_t, &
                     & loc_frac, &
                     & loc_sig
                call check_iostat(ios,__LINE__,__FILE__)
                CLOSE(unit=out,iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
             end SELECT
          end if
       END DO
       ! ------------------------------------------------------------- ! forcing flux -- ocean
       DO l=3,n_l_ocn
          io = conv_iselected_io(l)
          if ( force_flux_ocn_select(io) .OR. ((par_force_restore_ohmega > const_real_nullsmall) .AND. ocn_select(io)))  then
             loc_filename=fun_data_timeseries_filename( &
                  & dum_t,par_outdir_name, &
                  & 'timeseries','forcing_focn_AVE'//TRIM(string_ocn(io)),string_results_ext &
                  & )
             SELECT CASE (ocn_type(io))
             CASE (0,1)
                loc_sig = int_diag_forcing_ocn_sig(io)/int_t_sig
                call check_unit(out,__LINE__,__FILE__)
                OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
                WRITE(unit=out,fmt='(f12.3,e15.7,f12.3)',iostat=ios) &
                     & loc_t, &
                     & loc_sig
                call check_iostat(ios,__LINE__,__FILE__)
                CLOSE(unit=out,iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
             case (n_itype_min:n_itype_max)
                loc_tot = int_diag_forcing_ocn_sig(ocn_dep(io))/int_t_sig
                loc_frac = int_diag_forcing_ocn_sig(io)/int_t_sig
                loc_standard = const_standards(ocn_type(io))
                loc_sig = fun_calc_isotope_delta(loc_tot,loc_frac,loc_standard,.TRUE.,const_nulliso)
                call check_unit(out,__LINE__,__FILE__)
                OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
                WRITE(unit=out,fmt='(f12.3,e15.7,f12.3)',iostat=ios) &
                     & loc_t, &
                     & loc_frac, &
                     & loc_sig
                call check_iostat(ios,__LINE__,__FILE__)
                CLOSE(unit=out,iostat=ios)
                call check_iostat(ios,__LINE__,__FILE__)
             end SELECT
          end if
       END DO
       ! ------------------------------------------------------------- ! misc diagnostics
       ! NOTE: also save diagnozed fluxes from 'normal' pCO2 flux and restoring forcing
       DO idm2D=1,n_diag_misc_2D
          loc_filename = fun_data_timeseries_filename(loc_t, &
               & par_outdir_name,'timeseries','forcing_inversion_' &
               & //trim(string_diag_misc_2D(idm2D)),string_results_ext)
          if (idm2D == idiag_misc_2D_FpCO2_13C) then
             loc_tot  = int_diag_misc_2D_sig(idiag_misc_2D_FpCO2)
             loc_frac = int_diag_misc_2D_sig(idiag_misc_2D_FpCO2_13C)
             loc_standard = const_standards(atm_type(ia_pCO2_13C))
             loc_sig = fun_calc_isotope_delta(loc_tot,loc_frac,loc_standard,.TRUE.,const_nulliso)
             call check_unit(out,__LINE__,__FILE__)
             OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             WRITE(unit=out,fmt='(f12.3,e15.7,f12.3)',iostat=ios) &
                  & loc_t,                                  &
                  & loc_frac, &
                  & loc_sig
             call check_iostat(ios,__LINE__,__FILE__)
             CLOSE(unit=out,iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
          elseif (idm2D == idiag_misc_2D_FDIC_13C) then
             loc_tot  = int_diag_misc_2D_sig(idiag_misc_2D_FDIC)
             loc_frac = int_diag_misc_2D_sig(idiag_misc_2D_FDIC_13C)
             loc_standard = const_standards(ocn_type(io_DIC_13C))
             loc_sig = fun_calc_isotope_delta(loc_tot,loc_frac,loc_standard,.TRUE.,const_nulliso)
             call check_unit(out,__LINE__,__FILE__)
             OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             WRITE(unit=out,fmt='(f12.3,e15.7,f12.3)',iostat=ios) &
                  & loc_t,                                  &
                  & loc_frac, &
                  & loc_sig
             call check_iostat(ios,__LINE__,__FILE__)
             CLOSE(unit=out,iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
          elseif (idm2D == idiag_misc_2D_FCa_44Ca) then
             loc_tot  = int_diag_misc_2D_sig(idiag_misc_2D_FCa)
             loc_frac = int_diag_misc_2D_sig(idiag_misc_2D_FCa_44Ca)
             loc_standard = const_standards(ocn_type(io_Ca_44Ca))
             loc_sig = fun_calc_isotope_delta(loc_tot,loc_frac,loc_standard,.TRUE.,const_nulliso)
             call check_unit(out,__LINE__,__FILE__)
             OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             WRITE(unit=out,fmt='(f12.3,e15.7,f12.3)',iostat=ios) &
                  & loc_t,                                  &
                  & loc_frac, &
                  & loc_sig
             call check_iostat(ios,__LINE__,__FILE__)
             CLOSE(unit=out,iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
          else
             loc_tot  = int_diag_misc_2D_sig(idm2D)
             call check_unit(out,__LINE__,__FILE__)
             OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             WRITE(unit=out,fmt='(f12.3,e15.7)',iostat=ios) &
                  & loc_t,                                  &
                  & loc_tot
             call check_iostat(ios,__LINE__,__FILE__)
             CLOSE(unit=out,iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
          endif
       end DO
    END IF
    ! ---------------------------------------------------------------- !
    ! PROXIES!!!
    ! ---------------------------------------------------------------- !
    If (ctrl_save_basic_proxies) then
       ! ------------------------------------------------------------- ! atmospheric CO2 D14C
       IF (atm_select(ia_pCO2_14C)) THEN
          loc_tot  = int_ocnatm_sig(atm_dep(ia_pCO2))/int_t_sig
          loc_frac = int_ocnatm_sig(ia_pCO2_13C)/int_t_sig
          loc_standard = const_standards(atm_type(ia_pCO2_13C))
          loc_d13C = fun_calc_isotope_delta(loc_tot,loc_frac,loc_standard,.FALSE.,const_nulliso)
          loc_frac = int_ocnatm_sig(ia_pCO2_14C)/int_t_sig
          loc_standard = const_standards(atm_type(ia_pCO2_14C))
          loc_d14C = fun_calc_isotope_delta(loc_tot,loc_frac,loc_standard,.FALSE.,const_nulliso)
          loc_sig = fun_convert_delta14CtoD14C(loc_d13C,loc_d14C)
          loc_filename=fun_data_timeseries_filename( &
               & dum_t,par_outdir_name,'timeseries','proxy_atm_D14C',string_results_ext)
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          WRITE(unit=out,fmt='(f12.3,f12.3)',iostat=ios) loc_t,loc_sig
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
       end IF
       ! ------------------------------------------------------------- ! Sr diagnostics
       IF (ocn_select(io_Sr_87Sr) .AND. ocn_select(io_Sr_88Sr)) THEN
          ! all Sr species
          loc_filename=fun_data_timeseries_filename(loc_t, &
               & par_outdir_name,'timeseries','proxy_Sr_ocn_Sr',string_results_ext)
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          WRITE(unit=out,fmt='(f12.3,4e15.7)',iostat=ios) &
               & loc_t, &
               & int_ocn_sig(io_Sr)/int_t_sig, &
               & (int_ocn_sig(io_Sr)-int_ocn_sig(io_Sr_87Sr)-int_ocn_sig(io_Sr_88Sr))/int_t_sig, &
               & int_ocn_sig(io_Sr_87Sr)/int_t_sig, &
               & int_ocn_sig(io_Sr_88Sr)/int_t_sig
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          ! 87Sr
          ! NOTE: 87Sr/86Sr == 87Sr / (Sr(tot) - 87Sr - 88Sr)
          !       in calculations, variable loc_tot == 86Sr
          loc_filename=fun_data_timeseries_filename(loc_t, &
               & par_outdir_name,'timeseries','proxy_Sr_ocn_r87Sr',string_results_ext)
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          loc_tot = int_ocn_sig(io_Sr)-int_ocn_sig(io_Sr_87Sr)-int_ocn_sig(io_Sr_88Sr)
          loc_frac = int_ocn_sig(io_Sr_87Sr)/int_t_sig
          if (loc_tot > const_real_nullsmall) then
             loc_sig = int_ocn_sig(io_Sr_87Sr)/loc_tot
          else
             loc_sig = -999.9
          end if
          WRITE(unit=out,fmt='(f12.3,e15.7,f12.7)',iostat=ios) &
               & loc_t, &
               & loc_frac, &
               & loc_sig
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          ! 88Sr
          loc_filename=fun_data_timeseries_filename(loc_t, &
               & par_outdir_name,'timeseries','proxy_Sr_ocn_d88Sr',string_results_ext)
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          loc_tot  = (int_ocn_sig(io_Sr)-int_ocn_sig(io_Sr_87Sr)-int_ocn_sig(io_Sr_88Sr))/int_t_sig
          loc_frac = int_ocn_sig(io_Sr_88Sr)/int_t_sig
          loc_standard = const_standardsR(ocn_type(io_Sr_88Sr))
          loc_sig = fun_calc_isotope_deltaR(loc_tot,loc_frac,loc_standard,const_real_null)
          WRITE(unit=out,fmt='(f12.3,2e15.7,f12.7)',iostat=ios) &
               & loc_t, &
               & loc_frac, &
               & loc_sig
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          ! all Sr species
          loc_filename=fun_data_timeseries_filename(loc_t, &
               & par_outdir_name,'timeseries','proxy_Sr_fexport_Sr',string_results_ext)
          call check_unit(out,__LINE__,__FILE__)
          OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          WRITE(unit=out,fmt='(f12.3,4e15.7)',iostat=ios) &
               & loc_t, &
               & int_fexport_sig(is_SrCO3)/int_t_sig, &
               & (int_fexport_sig(is_SrCO3)-int_fexport_sig(is_SrCO3_87Sr)-int_fexport_sig(is_SrCO3_88Sr))/int_t_sig, &
               & int_fexport_sig(is_SrCO3_87Sr)/int_t_sig, &
               & int_fexport_sig(is_SrCO3_88Sr)/int_t_sig
          call check_iostat(ios,__LINE__,__FILE__)
          CLOSE(unit=out,iostat=ios)
          call check_iostat(ios,__LINE__,__FILE__)
          IF (flag_sedgem) THEN
             ! (1) OCN -> SED FLUXES
             ! all Sr species
             loc_filename=fun_data_timeseries_filename(loc_t, &
                  & par_outdir_name,'timeseries','proxy_Sr_focnsed_Sr',string_results_ext)
             call check_unit(out,__LINE__,__FILE__)
             OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             WRITE(unit=out,fmt='(f12.3,4e15.7)',iostat=ios) &
                  & loc_t, &
                  & int_focnsed_sig(is_SrCO3)/int_t_sig, &
                  & (int_focnsed_sig(is_SrCO3)-int_focnsed_sig(is_SrCO3_87Sr)-int_focnsed_sig(is_SrCO3_88Sr))/int_t_sig, &
                  & int_focnsed_sig(is_SrCO3_87Sr)/int_t_sig, &
                  & int_focnsed_sig(is_SrCO3_88Sr)/int_t_sig
             call check_iostat(ios,__LINE__,__FILE__)
             CLOSE(unit=out,iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             ! 87Sr
             ! NOTE: 87Sr/86Sr == 87Sr / (Sr(tot) - 87Sr - 88Sr)
             loc_filename=fun_data_timeseries_filename(loc_t, &
                  & par_outdir_name,'timeseries','proxy_Sr_focnsed_r87Sr',string_results_ext)
             call check_unit(out,__LINE__,__FILE__)
             OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             loc_tot = int_focnsed_sig(is_SrCO3)-int_focnsed_sig(is_SrCO3_87Sr)-int_focnsed_sig(is_SrCO3_88Sr)
             if (loc_tot > const_real_nullsmall) then
                loc_sig = int_focnsed_sig(is_SrCO3_87Sr)/loc_tot
             else
                loc_sig = -999.9
             end if
             WRITE(unit=out,fmt='(f12.3,e15.7,f12.7)',iostat=ios) &
                  & loc_t, &
                  & int_focnsed_sig(is_SrCO3_87Sr), &
                  & loc_sig
             call check_iostat(ios,__LINE__,__FILE__)
             CLOSE(unit=out,iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             ! 88Sr
             loc_filename=fun_data_timeseries_filename(loc_t, &
                  & par_outdir_name,'timeseries','proxy_Sr_focnsed_d88Sr',string_results_ext)
             call check_unit(out,__LINE__,__FILE__)
             OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             loc_tot  = (int_focnsed_sig(is_SrCO3)-int_focnsed_sig(is_SrCO3_87Sr)-int_focnsed_sig(is_SrCO3_88Sr))/int_t_sig
             loc_frac = int_focnsed_sig(is_SrCO3_88Sr)/int_t_sig
             loc_standard = const_standardsR(ocn_type(io_Sr_88Sr))
             loc_sig = fun_calc_isotope_deltaR(loc_tot,loc_frac,loc_standard,const_real_null)
             WRITE(unit=out,fmt='(f12.3,e15.7,f12.7)',iostat=ios) &
                  & loc_t, &
                  & loc_frac, &
                  & loc_sig
             call check_iostat(ios,__LINE__,__FILE__)
             CLOSE(unit=out,iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             ! (2) SED -> OCN FLUXES
             ! all Sr species
             loc_filename=fun_data_timeseries_filename(loc_t, &
                  & par_outdir_name,'timeseries','proxy_Sr_fsedocn_Sr',string_results_ext)
             call check_unit(out,__LINE__,__FILE__)
             OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             WRITE(unit=out,fmt='(f12.3,4e15.7)',iostat=ios) &
                  & loc_t, &
                  & int_fsedocn_sig(io_Sr)/int_t_sig, &
                  & (int_fsedocn_sig(io_Sr)-int_fsedocn_sig(io_Sr_87Sr)-int_fsedocn_sig(io_Sr_88Sr))/int_t_sig, &
                  & int_fsedocn_sig(io_Sr_87Sr)/int_t_sig, &
                  & int_fsedocn_sig(io_Sr_88Sr)/int_t_sig
             call check_iostat(ios,__LINE__,__FILE__)
             CLOSE(unit=out,iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             ! 87Sr
             ! NOTE: 87Sr/86Sr == 87Sr / (Sr(tot) - 87Sr - 88Sr)
             loc_filename=fun_data_timeseries_filename(loc_t, &
                  & par_outdir_name,'timeseries','proxy_Sr_fsedocn_r87Sr',string_results_ext)
             call check_unit(out,__LINE__,__FILE__)
             OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             loc_tot = int_fsedocn_sig(io_Sr)-int_fsedocn_sig(io_Sr_87Sr)-int_fsedocn_sig(io_Sr_88Sr)
             if (abs(loc_tot) > const_real_nullsmall) then
                loc_sig = int_fsedocn_sig(io_Sr_87Sr)/loc_tot
             else
                loc_sig = -999.9
             end if
             WRITE(unit=out,fmt='(f12.3,e15.7,f12.7)',iostat=ios) &
                  & loc_t, &
                  & int_fsedocn_sig(io_Sr_87Sr), &
                  & loc_sig
             call check_iostat(ios,__LINE__,__FILE__)
             CLOSE(unit=out,iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             ! 88Sr
             loc_filename=fun_data_timeseries_filename(loc_t, &
                  & par_outdir_name,'timeseries','proxy_Sr_fsedocn_d88Sr',string_results_ext)
             call check_unit(out,__LINE__,__FILE__)
             OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             loc_tot  = (int_fsedocn_sig(io_Sr)-int_fsedocn_sig(io_Sr_87Sr)-int_fsedocn_sig(io_Sr_88Sr))/int_t_sig
             loc_frac = int_fsedocn_sig(io_Sr_88Sr)/int_t_sig
             loc_standard = const_standardsR(ocn_type(io_Sr_88Sr))
             loc_sig = fun_calc_isotope_deltaR(loc_tot,loc_frac,loc_standard,const_real_null)
             WRITE(unit=out,fmt='(f12.3,e15.7,f12.7)',iostat=ios) &
                  & loc_t, &
                  & loc_frac, &
                  & loc_sig
             call check_iostat(ios,__LINE__,__FILE__)
             CLOSE(unit=out,iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
          end if
          ! ------------------------------------------------------------- ! Os diagnostics
          IF (ocn_select(io_Os_187Os) .AND. ocn_select(io_Os_188Os)) THEN
             ! all Sr species
             loc_filename=fun_data_timeseries_filename(loc_t, &
                  & par_outdir_name,'timeseries','proxy_Os_ocn_Os',string_results_ext)
             call check_unit(out,__LINE__,__FILE__)
             OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             WRITE(unit=out,fmt='(f12.3,4e15.7)',iostat=ios) &
                  & loc_t, &
                  & int_ocn_sig(io_Os)/int_t_sig, &
                  & int_ocn_sig(io_Os_188Os)/int_t_sig, &
                  & int_ocn_sig(io_Os_187Os)/int_t_sig, &
                  & (int_ocn_sig(io_Os)-int_ocn_sig(io_Os_187Os)-int_ocn_sig(io_Os_188Os))/int_t_sig
             call check_iostat(ios,__LINE__,__FILE__)
             CLOSE(unit=out,iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             ! 187Os
             loc_filename=fun_data_timeseries_filename(loc_t, &
                  & par_outdir_name,'timeseries','proxy_Os_ocn_r187Os',string_results_ext)
             call check_unit(out,__LINE__,__FILE__)
             OPEN(unit=out,file=loc_filename,action='write',status='old',position='append',iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
             loc_frac = int_ocn_sig(io_Os_187Os)/int_t_sig
             if (int_ocn_sig(io_Os_188Os) > const_real_nullsmall) then
                loc_sig = int_ocn_sig(io_Os_187Os)/int_ocn_sig(io_Os_188Os)
             else
                loc_sig = -999.9
             end if
             WRITE(unit=out,fmt='(f12.3,e15.7,f12.7)',iostat=ios) &
                  & loc_t, &
                  & loc_frac, &
                  & loc_sig
             call check_iostat(ios,__LINE__,__FILE__)
             CLOSE(unit=out,iostat=ios)
             call check_iostat(ios,__LINE__,__FILE__)
          end if
       end if
    end if
    ! ---------------------------------------------------------------- !
    ! END
    ! ---------------------------------------------------------------- !        
  END SUBROUTINE sub_data_save_runtime
  ! ****************************************************************************************************************************** !


  ! ****************************************************************************************************************************** !
  ! SAVE GLOBAL DATA
  SUBROUTINE sub_data_save_global_snap(dum_t,dum_sfcatm1)
    USE genie_util, ONLY:check_unit,check_iostat
    ! dummy arguments
    REAL,INTENT(IN)::dum_t
    REAL,DIMENSION(n_atm,n_i,n_j),INTENT(in)::dum_sfcatm1      ! atmosphere composition interface array
    ! local variables
    INTEGER::l,ia,io,is,ios
    real::loc_tot,loc_frac,loc_standard
    real::loc_atm_ave,loc_ocn_ave,loc_sed_ave
    real::loc_ocn_tot_M,loc_ocn_tot_A
    CHARACTER(len=255)::loc_filename

    ! *** set local parameters ***
    loc_filename= &
         & fun_data_timesnap_filename( &
         & dum_t,par_outdir_name,trim(par_outfile_name)//'_year','diag_GLOBAL_SNAP',string_results_ext)
    ! total ocean mass
    loc_ocn_tot_M = sum(phys_ocn(ipo_M,:,:,:))
    ! ocean surface area
    loc_ocn_tot_A = sum(phys_ocn(ipo_A,:,:,n_k))

    ! *** save data - OPEN FILE ***
    call check_unit(out,__LINE__,__FILE__)
    OPEN(unit=out,file=TRIM(loc_filename),action='write',iostat=ios)
    call check_iostat(ios,__LINE__,__FILE__)

    ! *** save data - ALL ***
    ! write atmospheric data
    DO l=3,n_l_atm
       ia = conv_iselected_ia(l)
       SELECT CASE (atm_type(ia))
       CASE (1)
          loc_atm_ave = &
               & SUM(phys_ocnatm(ipoa_A,:,:)*dum_sfcatm1(ia,:,:))/SUM(phys_ocnatm(ipoa_A,:,:))
          write(unit=out,fmt='(A13,A16,A3,f10.3,A15,A5,E15.7,A4)',iostat=ios) &
               & ' Atmospheric ',string_atm(ia),' : ', &
               & conv_mol_umol*loc_atm_ave, &
               & ' uatm          ', &
               & ' <-> ', &
               & conv_atm_mol*loc_atm_ave, &
               & ' mol'
          call check_iostat(ios,__LINE__,__FILE__)
       case (n_itype_min:n_itype_max)
          loc_tot = &
               & SUM(phys_ocnatm(ipoa_A,:,:)*dum_sfcatm1(atm_dep(ia),:,:))/SUM(phys_ocnatm(ipoa_A,:,:))
          loc_frac =  &
               & SUM(phys_ocnatm(ipoa_A,:,:)*dum_sfcatm1(ia,:,:))/SUM(phys_ocnatm(ipoa_A,:,:))
          loc_standard = const_standards(atm_type(ia))
          loc_atm_ave = fun_calc_isotope_delta(loc_tot,loc_frac,loc_standard,.FALSE.,const_nulliso)
          write(unit=out,fmt='(A13,A16,A3,f10.3,A5)',iostat=ios) &
               & ' Atmospheric ',string_atm(ia),' : ', &
               & loc_atm_ave, &
               & ' o/oo'
          call check_iostat(ios,__LINE__,__FILE__)
       end SELECT
    END DO
    ! write ocean data
    DO l=1,n_l_ocn
       io = conv_iselected_io(l)
       SELECT CASE (ocn_type(io))
       CASE (0)
          loc_ocn_ave = &
               & SUM(phys_ocn(ipo_M,:,:,:)*ocn(io,:,:,:))/loc_ocn_tot_M
          if (io == io_T) then
             write(unit=out,fmt='(A7,A16,A9,f10.3,A10)',iostat=ios) &
                  & ' Ocean ',string_ocn(io),'       : ',           &
                  & loc_ocn_ave - const_zeroC,                      &
                  & ' degrees C'
             call check_iostat(ios,__LINE__,__FILE__)
          else
             write(unit=out,fmt='(A7,A16,A9,f10.3,A4)',iostat=ios) &
                  & ' Ocean ',string_ocn(io),'       : ',          &
                  & loc_ocn_ave,                                   &
                  & ' PSU'
          end if
       CASE (1)
          loc_ocn_ave = &
               & SUM(phys_ocn(ipo_M,:,:,:)*ocn(io,:,:,:))/loc_ocn_tot_M
          write(unit=out,fmt='(A7,A16,A9,f10.3,A15,A5,E15.7,A4)',iostat=ios) &
               & ' Ocean ',string_ocn(io),'       : ', &
               & conv_mol_umol*loc_ocn_ave, &
               & ' umol kg-1     ', &
               & ' <-> ', &
               & loc_ocn_tot_M*loc_ocn_ave, &
               & ' mol'
          call check_iostat(ios,__LINE__,__FILE__)
       case (n_itype_min:n_itype_max)
          loc_tot = &
               & SUM(phys_ocn(ipo_M,:,:,:)*ocn(ocn_dep(io),:,:,:))/loc_ocn_tot_M
          loc_frac =  &
               & SUM(phys_ocn(ipo_M,:,:,:)*ocn(io,:,:,:))/loc_ocn_tot_M
          loc_standard = const_standards(ocn_type(io))
          loc_ocn_ave = fun_calc_isotope_delta(loc_tot,loc_frac,loc_standard,.FALSE.,const_nulliso)
          write(unit=out,fmt='(A7,A16,A9,f10.3,A10)',iostat=ios) &
               & ' Ocean ',string_ocn(io),'       : ', &
               & loc_ocn_ave, &
               & ' o/oo     '
          call check_iostat(ios,__LINE__,__FILE__)
       end SELECT
    END DO
    ! write export data
    DO l=1,n_l_sed
       is = conv_iselected_is(l)
       SELECT CASE (sed_type(is))
       CASE (1,2,4)
          loc_sed_ave = SUM(int_bio_settle_timeslice(is,:,:,n_k))/int_t_timeslice/loc_ocn_tot_A
          write(unit=out,fmt='(A13,A16,A3,f10.3,A15,A5,E15.7,A9)',iostat=ios) &
               & ' Export flux ',string_sed(is),' : ', &
               & conv_mol_umol*loc_sed_ave/conv_m2_cm2, &
               & ' umol cm-2 yr-1', &
               & ' <-> ', &
               & loc_ocn_tot_A*loc_sed_ave, &
               & ' mol yr-1'
          call check_iostat(ios,__LINE__,__FILE__)
       case (n_itype_min:n_itype_max)
          loc_tot  = SUM(int_bio_settle_timeslice(sed_dep(is),:,:,n_k))/int_t_timeslice/loc_ocn_tot_A
          loc_frac = SUM(int_bio_settle_timeslice(is,:,:,n_k))/int_t_timeslice/loc_ocn_tot_A
          loc_standard = const_standards(sed_type(is))
          loc_sed_ave = fun_calc_isotope_delta(loc_tot,loc_frac,loc_standard,.FALSE.,const_nulliso)
          write(unit=out,fmt='(A13,A16,A3,f10.3,A10)',iostat=ios) &
               & ' Rain flux   ',string_sed(is),' : ', &
               & loc_sed_ave, &
               & ' o/oo     '
          call check_iostat(ios,__LINE__,__FILE__)
       end SELECT
    END DO

    ! *** save data - CLOSE FILE ***
    call check_iostat(ios,__LINE__,__FILE__)
    CLOSE(unit=out)

  END SUBROUTINE sub_data_save_global_snap
  ! ****************************************************************************************************************************** !

  
  ! ****************************************************************************************************************************** !
  ! SAVE GLOBAL DATA
  SUBROUTINE sub_data_save_global_av()
    USE genie_util, ONLY:check_unit,check_iostat
    ! local variables
    INTEGER::i,j,k,l,ia,io,is,ios,ic,id
    integer::loc_k1
    real::loc_t,loc_dt,loc_K
    real::loc_tot,loc_frac,loc_standard
    real::loc_atm_ave,loc_ocn_ave,loc_sed_ave
    real::loc_ocn_tot_M,loc_ocnatm_tot_M,loc_ocn_tot_A,loc_ocnatm_tot_A
    real::loc_tot_POM,loc_tot_DOM
    CHARACTER(len=255)::loc_filename
    CHARACTER(len=31)::loc_string     !
    REAL,DIMENSION(n_phys_ocn,n_i,n_j,n_k)::loc_phys_ocn       !
    REAL,DIMENSION(n_ocn,n_i,n_j,n_k)::loc_ocn                 !
    REAL,DIMENSION(n_carbconst,n_i,n_j,n_k)::loc_carbconst     !
    REAL,DIMENSION(n_carb,n_i,n_j,n_k)::loc_carb               !
    REAL,DIMENSION(n_carbalk,n_i,n_j,n_k)::loc_carbalk         !

    ! *** initialize local variables ***
    loc_phys_ocn(:,:,:,:)  = 0.0
    loc_ocn(:,:,:,:)       = 0.0
    loc_carbconst(:,:,:,:) = 0.0
    loc_carb(:,:,:,:)      = 0.0
    loc_carbalk(:,:,:,:)   = 0.0

    ! *** set local parameters ***
    loc_dt = int_t_timeslice
    loc_filename= &
         & fun_data_timeslice_filename( &
         & par_outdir_name,'INFO_ocean_summary_AT','yrs',string_results_ext)
    IF (ctrl_misc_t_BP) THEN
       loc_t = par_data_save_timeslice(par_data_save_timeslice_i) + par_misc_t_end
    ELSE
       loc_t = par_misc_t_end - par_data_save_timeslice(par_data_save_timeslice_i)
    END IF
    ! ocean physics
    loc_phys_ocn(:,:,:,:) = int_phys_ocn_timeslice(:,:,:,:)/int_t_timeslice
    ! ocean tracers
    loc_ocn(:,:,:,:) = int_ocn_timeslice(:,:,:,:)/int_t_timeslice
    ! total ocean mass
    loc_ocn_tot_M = sum(phys_ocn(ipo_M,:,:,:))
    ! total ocean surface mass
    loc_ocnatm_tot_M = sum(phys_ocn(ipo_M,:,:,n_k))
    ! ocean surface area
    loc_ocn_tot_A = sum(phys_ocn(ipo_A,:,:,n_k))
    ! ocean surface area
    loc_ocnatm_tot_A = sum(phys_ocnatm(ipoa_A,:,:))

    ! *** solve carbonate system ***
    if (ocn_select(io_DIC) .AND. ocn_select(io_ALK)) then
       DO i=1,n_i
          DO j=1,n_j
             loc_k1 = goldstein_k1(i,j)
             DO k=goldstein_k1(i,j),n_k
                ! calculate carbonate dissociation constants
                CALL sub_calc_carbconst(           &
                     & loc_phys_ocn(ipo_Dmid,i,j,k), &
                     & loc_ocn(io_T,i,j,k),          &
                     & loc_ocn(io_S,i,j,k),          &
                     & loc_carbconst(:,i,j,k)        &
                     & )
                ! adjust carbonate constants
                if (ocn_select(io_Ca) .AND. ocn_select(io_Mg)) then
                   call sub_adj_carbconst(   &
                        & loc_ocn(io_Ca,i,j,k),  &
                        & loc_ocn(io_Mg,i,j,k),  &
                        & ocn(io_S,i,j,k), &
                        & ocn(io_T,i,j,k),&
                        & loc_phys_ocn(ipo_Dmid,i,j,k), &
                        & loc_carbconst(:,i,j,k) &
                        & )
                end if
                ! re-estimate Ca and borate concentrations from salinity (if not selected and therefore explicitly treated)
                IF (.NOT. ocn_select(io_Ca))  loc_ocn(io_Ca,i,j,n_k)  = fun_calc_Ca(loc_ocn(io_S,i,j,n_k))
                IF (.NOT. ocn_select(io_B))   loc_ocn(io_B,i,j,n_k)   = fun_calc_Btot(loc_ocn(io_S,i,j,n_k))
                IF (.NOT. ocn_select(io_SO4)) loc_ocn(io_SO4,i,j,n_k) = fun_calc_SO4tot(loc_ocn(io_S,i,j,n_k))
                IF (.NOT. ocn_select(io_F))   loc_ocn(io_F,i,j,n_k)   = fun_calc_Ftot(loc_ocn(io_S,i,j,n_k))
                ! seed default initial ocean pH
                loc_carb(ic_H,i,j,k) = 10**(-7.8)
                ! calculate carbonate chemistry
                CALL sub_calc_carb(            &
                     & 'biogem_data_ascii.f90/sub_data_save_global_av', &
                     & .false.,                &
                     & par_carbchem_pH_tolerance,  &
                     & loc_ocn(io_DIC,i,j,k),  &
                     & loc_ocn(io_ALK,i,j,k),  &
                     & loc_ocn(io_Ca,i,j,k),   &
                     & loc_ocn(io_PO4,i,j,k),  &
                     & loc_ocn(io_SiO2,i,j,k), &
                     & loc_ocn(io_B,i,j,k),    &
                     & loc_ocn(io_SO4,i,j,k),  &
                     & loc_ocn(io_F,i,j,k),    &
                     & loc_ocn(io_H2S,i,j,k),  &
                     & loc_ocn(io_NH4,i,j,k),  &
                     & loc_carbconst(:,i,j,k), &
                     & loc_carb(:,i,j,k),      &
                     & loc_carbalk(:,i,j,k)    &
                     & )
             end do
          end DO
       end DO
    end IF

    ! *** save data - OPEN FILE ***
    call check_unit(out,__LINE__,__FILE__)
    OPEN(unit=out,file=TRIM(loc_filename),action='write',iostat=ios)
    call check_iostat(ios,__LINE__,__FILE__)

    ! *** save data - OPEN FILE HEADER ***
    ! write header
    Write(unit=out,fmt=*) '=========================='
    Write(unit=out,fmt=*) 'GLOBAL DIAGNOSTICS'
    Write(unit=out,fmt=*) '=========================='
    Write(unit=out,fmt=*) ' '
    write(unit=out,fmt='(A23,f12.3)',iostat=ios) &
         & ' Year ............... : ',              &
         & loc_t
    call check_iostat(ios,__LINE__,__FILE__)
    write(unit=out,fmt='(A23,f12.3,A6)',iostat=ios) &
         & ' Integration interval : ',              &
         & int_t_timeslice,                        &
         & ' yr'
    call check_iostat(ios,__LINE__,__FILE__)

    ! *** save data - MISC / GLOBAL PHYSICAL PROPERTIES ***
    ! write misc data
    Write(unit=out,fmt=*) ' '
    Write(unit=out,fmt=*) '--------------------------'
    Write(unit=out,fmt=*) 'MISCELLANEOUS PROPERTIES'
    Write(unit=out,fmt=*) ' '
    Write(unit=out,fmt='(A52,E15.7,A3)',iostat=ios) &
         & ' Global surface area ............................ : ', &
         & loc_ocnatm_tot_A, &
         & ' m2'
    call check_iostat(ios,__LINE__,__FILE__)
    Write(unit=out,fmt='(A52,E15.7,A3)',iostat=ios) &
         & ' Global ocean k = n_k (surface) area ............ : ', &
         & SUM(loc_phys_ocn(ipo_A,:,:,n_k)), &
         & ' m2'
    call check_iostat(ios,__LINE__,__FILE__)
    Write(unit=out,fmt='(A52,E15.7,A3)',iostat=ios) &
         & ' Global ocean k=(n_k-1) (sub-surface layer) area  : ', &
         & SUM(loc_phys_ocn(ipo_A,:,:,n_k - 1)), &
         & ' m2'
    call check_iostat(ios,__LINE__,__FILE__)
    Write(unit=out,fmt='(A52,E15.7,A3)',iostat=ios) &
         & ' Global ocean volume ............................ : ', &
         & SUM(loc_phys_ocn(ipo_V,:,:,:)), &
         & ' m3'
    call check_iostat(ios,__LINE__,__FILE__)
    loc_K = sum( &
         & phys_ocnatm(ipoa_A,:,:)*int_phys_ocnatm_timeslice(ipoa_KCO2,:,:)* &
         & (1.0 - int_phys_ocnatm_timeslice(ipoa_seaice,:,:)) &
         & ) &
         & / &
         & sum( &
         & phys_ocnatm(ipoa_A,:,:)*int_phys_ocn_timeslice(ipo_mask_ocn,:,:,n_k)* &
         & (1.0 - int_phys_ocnatm_timeslice(ipoa_seaice,:,:)) &
         & )
    Write(unit=out,fmt='(A52,f10.6,A25)',iostat=ios) &
         & ' Global mean air-sea coefficient, K(CO2) ........ : ', &
         & loc_K, &
         & '      mol m-2 yr-1 uatm-1'
    call check_iostat(ios,__LINE__,__FILE__)

    ! *** save data - ATMOSPHERIC TRACER PROPERTIES ***
    ! write atmospheric data
    Write(unit=out,fmt=*) ' '
    Write(unit=out,fmt=*) '--------------------------'
    Write(unit=out,fmt=*) 'ATMOSPHERIC PROPERTIES'
    Write(unit=out,fmt=*) ' '
    DO l=3,n_l_atm
       ia = conv_iselected_ia(l)
       SELECT CASE (atm_type(ia))
       CASE (1)
          loc_atm_ave = &
               & SUM(phys_ocnatm(ipoa_A,:,:)*int_sfcatm1_timeslice(ia,:,:)/int_t_timeslice)/SUM(phys_ocnatm(ipoa_A,:,:))
          write(unit=out,fmt='(A13,A16,A3,f10.3,A5)',iostat=ios) &
               & ' Atmospheric ',string_atm(ia),' : ', &
               & conv_mol_umol*loc_atm_ave, &
               & ' uatm'
          call check_iostat(ios,__LINE__,__FILE__)
       case (n_itype_min:n_itype_max)
          loc_tot = &
               & SUM(phys_ocnatm(ipoa_A,:,:)*int_sfcatm1_timeslice(atm_dep(ia),:,:)/int_t_timeslice)/SUM(phys_ocnatm(ipoa_A,:,:))
          loc_frac =  &
               & SUM(phys_ocnatm(ipoa_A,:,:)*int_sfcatm1_timeslice(ia,:,:)/int_t_timeslice)/SUM(phys_ocnatm(ipoa_A,:,:))
          loc_standard = const_standards(atm_type(ia))
          loc_atm_ave = fun_calc_isotope_delta(loc_tot,loc_frac,loc_standard,.FALSE.,const_nulliso)
          write(unit=out,fmt='(A13,A16,A3,f10.3,A5)',iostat=ios) &
               & ' Atmospheric ',string_atm(ia),' : ', &
               & loc_atm_ave, &
               & ' o/oo'
          call check_iostat(ios,__LINE__,__FILE__)
       end SELECT
    END DO

    ! *** save data - OCEAN TRACER PROPERTIES ***
    ! write ocean data
    Write(unit=out,fmt=*) ' '
    Write(unit=out,fmt=*) '--------------------------'
    Write(unit=out,fmt=*) 'BULK OCEAN PROPERTIES'
    Write(unit=out,fmt=*) ' '
    DO l=1,n_l_ocn
       io = conv_iselected_io(l)
       SELECT CASE (ocn_type(io))
       CASE (0)
          loc_ocn_ave = &
               & SUM(loc_phys_ocn(ipo_M,:,:,:)*loc_ocn(io,:,:,:))/loc_ocn_tot_M
          if (io == io_T) then
             write(unit=out,fmt='(A7,A16,A9,f10.3,A10)',iostat=ios) &
                  & ' Ocean ',string_ocn(io),' ..... : ',           &
                  & loc_ocn_ave - const_zeroC,                      &
                  & ' degrees C'
             call check_iostat(ios,__LINE__,__FILE__)
          else
             write(unit=out,fmt='(A7,A16,A9,f10.3,A4)',iostat=ios) &
                  & ' Ocean ',string_ocn(io),' ..... : ',          &
                  & loc_ocn_ave,                                   &
                  & ' PSU'
          end if
       CASE (1)
          loc_ocn_ave = &
               & SUM(loc_phys_ocn(ipo_M,:,:,:)*loc_ocn(io,:,:,:))/loc_ocn_tot_M
          write(unit=out,fmt='(A7,A16,A9,f10.3,A10,A5,E15.7,A4)',iostat=ios) &
               & ' Ocean ',string_ocn(io),' ..... : ', &
               & conv_mol_umol*loc_ocn_ave, &
               & ' umol kg-1', &
               & ' <-> ', &
               & loc_ocn_tot_M*loc_ocn_ave, &
               & ' mol'
          call check_iostat(ios,__LINE__,__FILE__)
       case (n_itype_min:n_itype_max)
          loc_tot = &
               & SUM(loc_phys_ocn(ipo_M,:,:,:)*loc_ocn(ocn_dep(io),:,:,:))/loc_ocn_tot_M
          loc_frac =  &
               & SUM(loc_phys_ocn(ipo_M,:,:,:)*loc_ocn(io,:,:,:))/loc_ocn_tot_M
          loc_standard = const_standards(ocn_type(io))
          loc_ocn_ave = fun_calc_isotope_delta(loc_tot,loc_frac,loc_standard,.FALSE.,const_nulliso)
          write(unit=out,fmt='(A7,A16,A9,f10.3,A10)',iostat=ios) &
               & ' Ocean ',string_ocn(io),' ..... : ', &
               & loc_ocn_ave, &
               & ' o/oo     '
          call check_iostat(ios,__LINE__,__FILE__)
       end SELECT
    END DO

    ! *** save data - CARBONATE CHEMSITRY ***
    ! write carbonate chemsitry data
    Write(unit=out,fmt=*) ' '
    Write(unit=out,fmt=*) '--------------------------'
    Write(unit=out,fmt=*) 'BULK OCEAN CARBONATE CHEMSITRY'
    Write(unit=out,fmt=*) ' '
    DO ic=1,n_carb
       SELECT CASE (ic)
       CASE (ic_conc_CO2,ic_conc_HCO3,ic_conc_CO3)
          loc_ocn_ave = &
               & SUM(loc_phys_ocn(ipo_M,:,:,:)*loc_carb(ic,:,:,:))/loc_ocn_tot_M
          write(unit=out,fmt='(A11,A16,A5,f10.3,A10,A5,E15.7,A4)',iostat=ios) &
               & ' Carb chem ',string_carb(ic),' . : ', &
               & conv_mol_umol*loc_ocn_ave, &
               & ' umol kg-1', &
               & ' <-> ', &
               & loc_ocn_tot_M*loc_ocn_ave, &
               & ' mol'
          call check_iostat(ios,__LINE__,__FILE__)
       end SELECT
    END DO
    ! -------------------------------------------------------- !
    
    ! -------------------------------------------------------- !
    ! *** save data - OCEAN AND SEDIMENTARY REMINERALIZATION ***
    ! -------------------------------------------------------- !
    ! NOTE: indexing of the remin array is: conv_lslo2idP(ls,lo) = n
    !       time-series saving is: int_diag_redox_sig(id)/int_t_sig / loc_ocn_tot_M*loc_sig
    ! NOTE: sediment fluxes are NET and there could be both consumption and production within the sediments of e.g., NO3
    ! write ocean and sediment data
    Write(unit=out,fmt=*) ' '
    Write(unit=out,fmt=*) '--------------------------'
    Write(unit=out,fmt=*) 'OCEAN AND SEDIMENTARY REMINERALIZATION'
    Write(unit=out,fmt=*) ' '
    if (ctrl_bio_remin_redox_save) then
       ! -------------------------------------------------------- ! O2 consumption
       if (ocn_select(io_O2)) then
          loc_tot_POM = sum ( loc_phys_ocn(ipo_M,:,:,:)* ( &
               & int_diag_redox_timeslice(conv_lslo2idP(is2l(is_POC),io2l(io_O2)),:,:,:) + &
               & int_diag_redox_timeslice(conv_lslo2idP(is2l(is_POP),io2l(io_O2)),:,:,:) &
               & ))/int_t_timeslice
          loc_tot_DOM = sum ( loc_phys_ocn(ipo_M,:,:,:)* ( &
               & int_diag_redox_timeslice(conv_lslo2idD(is2l(is_POC),io2l(io_O2)),:,:,:) + &
               & int_diag_redox_timeslice(conv_lslo2idD(is2l(is_POP),io2l(io_O2)),:,:,:) &
               & ))/int_t_timeslice
          If (flag_sedgem) then
             Write(unit=out,fmt='(A46,2E15.7,A10,A42)',iostat=ios)             &
                  & ' Global O2 consumtpion (C+P in POM, DOM) .. : ',          &
                  & -loc_tot_POM,-loc_tot_DOM,                                 &
                  & ' mol yr-1',' (water-column only)                      '
             Write(unit=out,fmt='(A46,E15.7,A15,A10,A42)',iostat=ios)          &
                  & '                                            : ',          &
                  & -sum(int_fsedocn_timeslice(io_O2,:,:)),'               ',  &
                  & ' mol yr-1',' (net sedimentary consumption)                '
             Write(unit=out,fmt='(A46,F9.3,A20)',iostat=ios)                   &
                  & '                                            = ',          &
                  & -1.0E-12*( loc_tot_POM+loc_tot_DOM+sum(int_fsedocn_timeslice(io_O2,:,:)) ),  &
                  & ' Tmol yr-1 O2 TOTAL '
          else
             Write(unit=out,fmt='(A46,2E15.7,A10,A42)',iostat=ios)             &
                  & ' Global O2 consumtpion (C+P in POM, DOM) .. : ',          &
                  & -loc_tot_POM,-loc_tot_DOM, &
                  & ' mol yr-1',' (including reflective boundary condition)'
             Write(unit=out,fmt='(A46,F9.3,A20)',iostat=ios)                   &
                  & '                                            = ',          &
                  & -1.0E-12*( loc_tot_POM+loc_tot_DOM ),                      &
                  & ' Tmol yr-1 O2 TOTAL '
          end if
          call check_iostat(ios,__LINE__,__FILE__)
       end if
       ! -------------------------------------------------------- ! NO3 consumption
       if (ocn_select(io_NO3)) then
          loc_tot_POM = sum ( loc_phys_ocn(ipo_M,:,:,:)* ( &
               & int_diag_redox_timeslice(conv_lslo2idP(is2l(is_POC),io2l(io_NO3)),:,:,:) + &
               & int_diag_redox_timeslice(conv_lslo2idP(is2l(is_POP),io2l(io_NO3)),:,:,:) &
               & ))/int_t_timeslice
          loc_tot_DOM = sum ( loc_phys_ocn(ipo_M,:,:,:)* ( &
               & int_diag_redox_timeslice(conv_lslo2idD(is2l(is_POC),io2l(io_NO3)),:,:,:) + &
               & int_diag_redox_timeslice(conv_lslo2idD(is2l(is_POP),io2l(io_NO3)),:,:,:) &
               & ))/int_t_timeslice
          If (flag_sedgem) then
             Write(unit=out,fmt='(A46,2E15.7,A10,A42)',iostat=ios)             &
                  & ' Global NO3 consumtpion (C+P in POM, DOM) . : ',          &
                  & -loc_tot_POM,-loc_tot_DOM, &
                  & ' mol yr-1',' (water-column only)                      '
             Write(unit=out,fmt='(A46,E15.7,A15,A10,A42)',iostat=ios)          &
                  & '                                            : ',          &
                  & -sum(int_fsedocn_timeslice(io_NO3,:,:)),'               ', &
                  & ' mol yr-1',' (net sedimentary consumption)                '
             Write(unit=out,fmt='(A46,F9.3,A20)',iostat=ios)                   &
                  & '                                            = ',          &
                  & -1.0E-12*( loc_tot_POM+loc_tot_DOM+sum(int_fsedocn_timeslice(io_NO3,:,:)) ),  &
                  & ' Tmol yr-1 NO3 TOTAL'
          else
             Write(unit=out,fmt='(A46,2E15.7,A10,A42)',iostat=ios)             &
                  & ' Global NO3 consumtpion (C+P in POM, DOM) . : ',          &
                  & -loc_tot_POM,-loc_tot_DOM,                                 &
                  & ' mol yr-1',' (including reflective boundary condition)'
             Write(unit=out,fmt='(A46,F9.3,A20)',iostat=ios)                   &
                  & '                                            : ',          &
                  & -1.0E-12*( loc_tot_POM+loc_tot_DOM ),  &
                  & ' Tmol yr-1 NO3 TOTAL'
          end if
          call check_iostat(ios,__LINE__,__FILE__)
       end if
       ! -------------------------------------------------------- ! SO4 consumption
       if (ocn_select(io_SO4)) then
          loc_tot_POM = sum ( loc_phys_ocn(ipo_M,:,:,:)* ( &
               & int_diag_redox_timeslice(conv_lslo2idP(is2l(is_POC),io2l(io_SO4)),:,:,:) + &
               & int_diag_redox_timeslice(conv_lslo2idP(is2l(is_POP),io2l(io_SO4)),:,:,:) &
               & ))/int_t_timeslice
          loc_tot_DOM = sum ( loc_phys_ocn(ipo_M,:,:,:)* ( &
               & int_diag_redox_timeslice(conv_lslo2idD(is2l(is_POC),io2l(io_SO4)),:,:,:) + &
               & int_diag_redox_timeslice(conv_lslo2idD(is2l(is_POP),io2l(io_SO4)),:,:,:) &
               & ))/int_t_timeslice
          If (flag_sedgem) then
             Write(unit=out,fmt='(A46,2E15.7,A10,A42)',iostat=ios)            &
                  & ' Global SO4 consumtpion (C+P in POM, DOM) . : ',         &
                  & -loc_tot_POM,-loc_tot_DOM, &
                  & ' mol yr-1',' (water-column only)                      '
             Write(unit=out,fmt='(A46,E15.7,A15,A10,A42)',iostat=ios)         &
                  & '                                            : ',         &
                  & -sum(int_fsedocn_timeslice(io_SO4,:,:)),'               ',&
                  & ' mol yr-1',' (net sedimentary consumption)                '
             Write(unit=out,fmt='(A46,F9.3,A20)',iostat=ios)                  &
                  & '                                            = ',         &
                  & -1.0E-12*( loc_tot_POM+loc_tot_DOM+sum(int_fsedocn_timeslice(io_SO4,:,:)) ),  &
                  & ' Tmol yr-1 SO4 TOTAL'
          else
             Write(unit=out,fmt='(A46,2E15.7,A10,A42)',iostat=ios)            &
                  & ' Global SO4 consumtpion (C+P in POM, DOM) . : ',         &
                  & -loc_tot_POM,-loc_tot_DOM, &
                  & ' mol yr-1',' (including reflective boundary condition)'
             Write(unit=out,fmt='(A46,F9.3,A20)',iostat=ios)                  &
                  & '                                            = ',         &
                  & -1.0E-12*( loc_tot_POM+loc_tot_DOM ),                     &
                  & ' Tmol yr-1 SO4 TOTl'
          end if
          call check_iostat(ios,__LINE__,__FILE__)
       end if
       ! -------------------------------------------------------- ! CH4 production
       if (ocn_select(io_CH4)) then
          ! NOTE: there is no relationship between CH4 and POP
          ! NOTE: CH4 production is positive vs. O2 and SO4 which are negative changes (i.e., consumption)
          loc_tot_POM = sum ( loc_phys_ocn(ipo_M,:,:,:)* ( &
               & int_diag_redox_timeslice(conv_lslo2idP(is2l(is_POC),io2l(io_CH4)),:,:,:) &
               & ))/int_t_timeslice
          loc_tot_DOM = sum ( loc_phys_ocn(ipo_M,:,:,:)* ( &
               & int_diag_redox_timeslice(conv_lslo2idD(is2l(is_POC),io2l(io_CH4)),:,:,:) &
               & ))/int_t_timeslice
          If (flag_sedgem) then
             Write(unit=out,fmt='(A46,2E15.7,A10,A42)',iostat=ios)            &
                  & ' Global CH4 production (C+P in POM, DOM) .. : ',         &
                  & loc_tot_POM,loc_tot_DOM, &
                  & ' mol yr-1',' (water-column only)                      '
             Write(unit=out,fmt='(A46,E15.7,A15,A10,A42)',iostat=ios)         &
                  & '                                                  : ',   &
                  & sum(int_fsedocn_timeslice(io_CH4,:,:)),'               ', &
                  & ' mol yr-1',' (sedimentary production)                 '
             Write(unit=out,fmt='(A46,F9.3,A20)',iostat=ios)                  &
                  & '                                            = ',         &
                  & 1.0E-12*( loc_tot_POM+loc_tot_DOM+sum(int_fsedocn_timeslice(io_CH4,:,:)) ),  &
                  & ' Tmol yr-1'
          else
             Write(unit=out,fmt='(A46,2E15.7,A10,A42)',iostat=ios)            &
                  & ' Global CH4 production (C+P in POM, DOM) .. : ',         &
                  & loc_tot_POM,loc_tot_DOM, &
                  & ' mol yr-1',' (including reflective boundary condition)'
             Write(unit=out,fmt='(A46,F9.3,A20)',iostat=ios)                  &
                  & '                                            = ',         &
                  & 1.0E-12*( loc_tot_POM+loc_tot_DOM ),                      &
                  & ' Tmol yr-1 CH4 TOTAL'
          end if
          call check_iostat(ios,__LINE__,__FILE__)
       end if
    else
       Write(unit=out,fmt=*) 'No remineralization summary output saved, set:'
       Write(unit=out,fmt=*) 'bg_ctrl_save_hidden_redox=.true.'
    end if
    ! -------------------------------------------------------- !

    ! -------------------------------------------------------- !
    ! *** save data - N-CYCLE ***
    ! -------------------------------------------------------- !
    ! write ocean and sediment data
    Write(unit=out,fmt=*) ' '
    Write(unit=out,fmt=*) '--------------------------'
    Write(unit=out,fmt=*) 'N-CYCLE'
    Write(unit=out,fmt=*) ' '
    
    if (sed_select(is_PON)) then
       ! -------------------------------------------------------- ! MISC TRANSFORMATIONS
       if (atm_select(ia_pN2)) then
          ! NOTE: int_diag_airsea_timeslice in units of mol yr-1
          loc_tot = sum( int_diag_airsea_timeslice(ia_pN2,:,:) )/int_t_timeslice
          Write(unit=out,fmt='(A46,E15.7,A10)',iostat=ios)             &
               & ' Global net ocn -> atm N2 flux ............ : ',    &
               & loc_tot,                                 &
               & ' mol yr-1'
          Write(unit=out,fmt='(A46,F9.3,A20)',iostat=ios)                   &
               & '                                            : ',          &
               & 14.0*2.0*1.0E-12*loc_tot,  &
               & ' Tg N yr-1 N2        '
       end if
       ! -------------------------------------------------------- ! PLANKTON TRANSFORMATIONS
       if (ocn_select(io_NO3)) then
          ! -------------------------------------------------------- ! NO3 uptake
          ! NOTE: int_diag_bio_timeslice in units of mol kg-1 yr-1
          loc_tot = SUM( phys_ocn(ipo_M,:,:,n_k) * int_diag_bio_timeslice(idiag_bio_dNO3,:,:) )/int_t_timeslice
          Write(unit=out,fmt='(A46,E15.7,A10)',iostat=ios)             &
               & ' Global biological NO3 uptake rate ........ : ',    &
               & loc_tot,                                 &
               & ' mol yr-1'
          Write(unit=out,fmt='(A46,F9.3,A20)',iostat=ios)                   &
               & '                                            : ',          &
               & 14.0*2.0*1.0E-12*loc_tot,  &
               & ' Tg N yr-1 NO3       '
       end if
       if (ocn_select(io_NH4)) then
          ! -------------------------------------------------------- ! NH4 assimilationn
          ! NOTE: int_diag_bio_timeslice in units of mol kg-1 yr-1
          loc_tot = SUM( phys_ocn(ipo_M,:,:,n_k) * int_diag_bio_timeslice(idiag_bio_NH4assim,:,:) )/int_t_timeslice
          Write(unit=out,fmt='(A46,E15.7,A10)',iostat=ios)             &
               & ' Global biological NH4 assimilation rate .. : ',    &
               & loc_tot,                                 &
               & ' mol yr-1'
          Write(unit=out,fmt='(A46,F9.3,A20)',iostat=ios)                   &
               & '                                            : ',          &
               & 14.0*1.0E-12*loc_tot,  &
               & ' Tg N yr-1 NH4       '
       end if
       if (ocn_select(io_N2)) then
          ! -------------------------------------------------------- ! N2 fixation
          ! NOTE: int_diag_bio_timeslice in units of mol kg-1 yr-1
          loc_tot = SUM( phys_ocn(ipo_M,:,:,n_k) * int_diag_bio_timeslice(idiag_bio_N2fixation,:,:) )/int_t_timeslice
          Write(unit=out,fmt='(A46,E15.7,A10)',iostat=ios)             &
               & ' Global biological N2 fixation rate ....... : ',    &
               & loc_tot,                                 &
               & ' mol yr-1'
          Write(unit=out,fmt='(A46,F9.3,A20)',iostat=ios)                   &
               & '                                            : ',          &
               & 14.0*2.0*1.0E-12*loc_tot,  &
               & ' Tg N yr-1 N2        '
       end if
       ! -------------------------------------------------------- ! WATER COLUMN AND SEDIMENTARY REDOX TRANSFORMATIONS
       if (ctrl_bio_remin_redox_save) then
          ! -------------------------------------------------------- ! NH4 oxidation
          if (ocn_select(io_NH4) .AND. ocn_select(io_NO3)) then
             ! NOTE: int_diag_redox_timeslice in units of mol kg-1 yr-1
             ! NOTE: first find the index of NH4 -> NO3 -- see sub_init_redox / biogem_data.f90
             loc_string = 'redox_NH4toNO3_dNO3'
             id = fun_find_str_i(trim(loc_string),string_diag_redox)
             loc_tot = sum ( loc_phys_ocn(ipo_M,:,:,:)*int_diag_redox_timeslice(id,:,:,:) )/int_t_timeslice
             Write(unit=out,fmt='(A46,E15.7,A10)',iostat=ios)             &
                  & ' Global NH4 oxidation rate ................ : ',    &
                  & loc_tot,                                 &
                  & ' mol yr-1'
             Write(unit=out,fmt='(A46,F9.3,A20)',iostat=ios)                   &
                  & '                                            : ',          &
                  & 14.0*1.0E-12*loc_tot,  &
                  & ' Tg N yr-1 N2        '
          end if
          ! -------------------------------------------------------- ! PON flux to the sediments
          loc_tot = SUM(int_focnsed_timeslice(is_PON,:,:))/int_t_timeslice
          Write(unit=out,fmt='(A46,E15.7,A10)',iostat=ios)             &
               & ' Global PON flux to the sediments ......... : ',    &
               & loc_tot,                                 &
               & ' mol yr-1'
          Write(unit=out,fmt='(A46,F9.3,A20)',iostat=ios)                   &
               & '                                            : ',          &
               & 14.0*1.0E-12*loc_tot,  &
               & ' Tg N yr-1 PON       '
          ! -------------------------------------------------------- ! NO3 redox consumption
          if (ocn_select(io_NO3)) then
             loc_tot_POM = sum ( loc_phys_ocn(ipo_M,:,:,:)* ( &
                  & int_diag_redox_timeslice(conv_lslo2idP(is2l(is_POC),io2l(io_NO3)),:,:,:) + &
                  & int_diag_redox_timeslice(conv_lslo2idP(is2l(is_POP),io2l(io_NO3)),:,:,:) &
                  & ))/int_t_timeslice
             loc_tot_DOM = sum ( loc_phys_ocn(ipo_M,:,:,:)* ( &
                  & int_diag_redox_timeslice(conv_lslo2idD(is2l(is_POC),io2l(io_NO3)),:,:,:) + &
                  & int_diag_redox_timeslice(conv_lslo2idD(is2l(is_POP),io2l(io_NO3)),:,:,:) &
                  & ))/int_t_timeslice
             If (flag_sedgem) then
                Write(unit=out,fmt='(A46,2E15.7,A10,A42)',iostat=ios)             &
                     & ' Global NO3 consumtpion rate (POM, DOM) ... : ',          &
                     & -loc_tot_POM,-loc_tot_DOM, &
                     & ' mol yr-1',' (water-column only)                      '
                Write(unit=out,fmt='(A46,E15.7,A15,A10,A42)',iostat=ios)          &
                     & '                                            : ',          &
                     & -sum(int_fsedocn_timeslice(io_NO3,:,:)),'               ', &
                     & ' mol yr-1',' (net sedimentary consumption)                '
                Write(unit=out,fmt='(A46,F9.3,A14)',iostat=ios)                   &
                     & '                                      TOTAL = ',          &
                     & -14.0*1.0E-12*( loc_tot_POM+loc_tot_DOM+sum(int_fsedocn_timeslice(io_NO3,:,:))/int_t_timeslice ),  &
                     & ' Tg N yr-1 NO3'
                Write(unit=out,fmt='(A46,F9.3,A46)',iostat=ios)                   &
                     & '                                     of which ',          &
                     & -14.0*1.0E-12*( sum(int_fsedocn_timeslice(io_NO3,:,:))/int_t_timeslice ),  &
                     & ' Tg N yr-1 is net sedimentary consumption     '
             else
                Write(unit=out,fmt='(A46,2E15.7,A10,A42)',iostat=ios)             &
                     & ' Global NO3 consumtpion rate (POM, DOM) ... : ',    &
                     & -loc_tot_POM,-loc_tot_DOM,                                 &
                     & ' mol yr-1',' (including reflective boundary condition)'
                Write(unit=out,fmt='(A46,F9.3,A14)',iostat=ios)                   &
                     & '                                      TOTAL : ',          &
                     & -14.0*1.0E-12*( loc_tot_POM+loc_tot_DOM ),  &
                     & ' Tg N yr-1 NO3'
             end if
             call check_iostat(ios,__LINE__,__FILE__)
          end if
          ! -------------------------------------------------------- ! NH4 production / ammonification
          if (ocn_select(io_NH4)) then
             loc_tot_POM = sum ( loc_phys_ocn(ipo_M,:,:,:)* ( &
                  & int_diag_redox_timeslice(conv_lslo2idP(is2l(is_PON),io2l(io_NH4)),:,:,:) &
                  & ))/int_t_timeslice
             loc_tot_DOM = sum ( loc_phys_ocn(ipo_M,:,:,:)* ( &
                  & int_diag_redox_timeslice(conv_lslo2idD(is2l(is_PON),io2l(io_NH4)),:,:,:) &
                  & ))/int_t_timeslice             
             If (flag_sedgem) then
                Write(unit=out,fmt='(A46,2E15.7,A10,A42)',iostat=ios)             &
                     & ' Global NH4 production rate (POM, DOM) .... : ',          &
                     & loc_tot_POM,loc_tot_DOM, &
                     & ' mol yr-1',' (water-column only)                      '
                Write(unit=out,fmt='(A46,E15.7,A15,A10,A42)',iostat=ios)          &
                     & '                                            : ',          &
                     & sum(int_fsedocn_timeslice(io_NH4,:,:)),'               ', &
                     & ' mol yr-1',' (sedimentary production)                 '
                Write(unit=out,fmt='(A46,F9.3,A14)',iostat=ios)                   &
                     & '                                      TOTAL = ',          &
                     & 14.0*1.0E-12*( loc_tot_POM+loc_tot_DOM+sum(int_fsedocn_timeslice(io_NH4,:,:))/int_t_timeslice ),  &
                     & ' Tg N yr-1 NH4'
                Write(unit=out,fmt='(A46,F9.3,A46)',iostat=ios)                   &
                     & '                                     of which ',          &
                     & 14.0*1.0E-12*( sum(int_fsedocn_timeslice(io_NH4,:,:))/int_t_timeslice ),  &
                     & ' Tg N yr-1 is sedimentary production          '
             else
                Write(unit=out,fmt='(A46,2E15.7,A10,A42)',iostat=ios)             &
                     & ' Global NH4 production rate (POM, DOM) .... : ',    &
                     & loc_tot_POM,loc_tot_DOM,                                 &
                     & ' mol yr-1',' (including reflective boundary condition)'
                Write(unit=out,fmt='(A46,F9.3,A14)',iostat=ios)                   &
                     & '                                      TOTAL : ',          &
                     & 14.0*1.0E-12*( loc_tot_POM+loc_tot_DOM ),  &
                     & ' Tg N yr-1 NH4'
             end if
             call check_iostat(ios,__LINE__,__FILE__)
          end if
          ! -------------------------------------------------------- ! N2 / denitrification
          if (ocn_select(io_N2)) then
             loc_tot_POM = sum ( loc_phys_ocn(ipo_M,:,:,:)* ( &
                  & int_diag_redox_timeslice(conv_lslo2idP(is2l(is_POC),io2l(io_N2)),:,:,:) + &
                  & int_diag_redox_timeslice(conv_lslo2idP(is2l(is_POP),io2l(io_N2)),:,:,:) + &
                  & int_diag_redox_timeslice(conv_lslo2idP(is2l(is_PON),io2l(io_N2)),:,:,:) &
                  & ))/int_t_timeslice
             loc_tot_DOM = sum ( loc_phys_ocn(ipo_M,:,:,:)* ( &
                  & int_diag_redox_timeslice(conv_lslo2idD(is2l(is_POC),io2l(io_N2)),:,:,:) + &
                  & int_diag_redox_timeslice(conv_lslo2idD(is2l(is_POP),io2l(io_N2)),:,:,:) + &
                  & int_diag_redox_timeslice(conv_lslo2idD(is2l(is_PON),io2l(io_N2)),:,:,:) &
                  & ))/int_t_timeslice             
             If (flag_sedgem) then
                Write(unit=out,fmt='(A46,2E15.7,A10,A42)',iostat=ios)             &
                     & ' Global N2 production rate (POM, DOM) ..... : ',          &
                     & loc_tot_POM,loc_tot_DOM, &
                     & ' mol yr-1',' (water-column only)                      '
                Write(unit=out,fmt='(A46,E15.7,A15,A10,A42)',iostat=ios)          &
                     & '                                            : ',          &
                     & sum(int_fsedocn_timeslice(io_N2,:,:)),'               ', &
                     & ' mol yr-1',' (sedimentary production)                 '
                Write(unit=out,fmt='(A46,F9.3,A20)',iostat=ios)                   &
                     & '                                            = ',          &
                     & 14.0*2.0*1.0E-12*( loc_tot_POM+loc_tot_DOM+sum(int_fsedocn_timeslice(io_N2,:,:))/int_t_timeslice ),  &
                     & ' Tg N yr-1 N2 TOTAL '
                Write(unit=out,fmt='(A46,F9.3,A46)',iostat=ios)                   &
                     & '                                              ',          &
                     & 14.0*2.0*1.0E-12*( sum(int_fsedocn_timeslice(io_N2,:,:))/int_t_timeslice ),  &
                     & ' Tg N yr-1 sedimentary production only        '
             else
                Write(unit=out,fmt='(A46,2E15.7,A10,A42)',iostat=ios)             &
                     & ' Global N2 production rate (POM, DOM) ..... : ',    &
                     & loc_tot_POM,loc_tot_DOM,                                 &
                     & ' mol yr-1',' (including reflective boundary condition)'
                Write(unit=out,fmt='(A46,F9.3,A13)',iostat=ios)                   &
                     & '                                      TOTAL : ',          &
                     & 14.0*2.0*1.0E-12*( loc_tot_POM+loc_tot_DOM ),  &
                     & ' Tg N yr-1 N2'
             end if
             call check_iostat(ios,__LINE__,__FILE__)
          end if
       else
          Write(unit=out,fmt=*) 'No remineralization summary output saved -- choose a save option that includes redox saving:'
          Write(unit=out,fmt=*) 'bg_par_data_save_level=[14,15,16,99]'
          Write(unit=out,fmt=*) 'or set:'
          Write(unit=out,fmt=*) 'bg_ctrl_bio_remin_redox_save=.true.'
       end if
    end if
    ! -------------------------------------------------------- !
    
    ! -------------------------------------------------------- !
    ! *** save data - BIOLOGICAL EXPLORT ***
    ! -------------------------------------------------------- !
    ! write export data
    Write(unit=out,fmt=*) ' '
    Write(unit=out,fmt=*) '------------------------------'
    Write(unit=out,fmt=*) 'EXPORT FLUX FROM THE OCEAN SURFACE'
    Write(unit=out,fmt=*) ' '
    DO l=1,n_l_sed
       is = conv_iselected_is(l)
       SELECT CASE (sed_type(is))
       CASE (1:7)
          ! NOTE:
          !      '1' -> assigned to primary biogenic phases; POM (POC), CaCO3, opal (all contributing to bulk composition)
          !      '2' -> assigned to abiotic material (contributing to bulk composition); det, ash
          !      '3' -> assigned to elemental components associated with POC; P, N, Cd, Fe
          !      '4' -> assigned to elemental components associated with CaCO3; Cd
          !      '5' -> assigned to elemental components associated with opal; Ge
          !      '6' -> assigned to elemental components associated with det; Li
          !      '7' -> assigned to particle-reactive scavenged elements; 231Pa, 230Th, Fe
          loc_sed_ave = SUM(int_bio_settle_timeslice(is,:,:,n_k))/int_t_timeslice/loc_ocn_tot_A
          write(unit=out,fmt='(A13,A16,A3,f10.3,A15,A5,E15.7,A9)',iostat=ios) &
               & ' Export flux ',string_sed(is),' : ', &
               & conv_mol_umol*loc_sed_ave/conv_m2_cm2, &
               & ' umol cm-2 yr-1', &
               & ' <-> ', &
               & loc_ocn_tot_A*loc_sed_ave, &
               & ' mol yr-1'
          call check_iostat(ios,__LINE__,__FILE__)
       case (n_itype_min:n_itype_max)
          ! (isotope tracers types)
          loc_tot  = SUM(int_bio_settle_timeslice(sed_dep(is),:,:,n_k))/int_t_timeslice/loc_ocn_tot_A
          loc_frac = SUM(int_bio_settle_timeslice(is,:,:,n_k))/int_t_timeslice/loc_ocn_tot_A
          loc_standard = const_standards(sed_type(is))
          loc_sed_ave = fun_calc_isotope_delta(loc_tot,loc_frac,loc_standard,.FALSE.,const_nulliso)
          write(unit=out,fmt='(A13,A16,A3,f10.3,A10)',iostat=ios) &
               & ' Export flux ',string_sed(is),' : ', &
               & loc_sed_ave, &
               & ' o/oo     '
          call check_iostat(ios,__LINE__,__FILE__)
       end SELECT
    END DO

    ! *** save data - SEDIMENTATION FLUX ***
    ! write sedimentation flux
    Write(unit=out,fmt=*) ' '
    Write(unit=out,fmt=*) '------------------------------'
    Write(unit=out,fmt=*) 'RAIN FLUX AT THE SEDIMENT SURFACE'
    Write(unit=out,fmt=*) ' '
    DO l=1,n_l_sed
       is = conv_iselected_is(l)
       SELECT CASE (sed_type(is))
       CASE (1:7)
          ! NOTE:
          !      '1' -> assigned to primary biogenic phases; POM (POC), CaCO3, opal (all contributing to bulk composition)
          !      '2' -> assigned to abiotic material (contributing to bulk composition); det, ash
          !      '3' -> assigned to elemental components associated with POC; P, N, Cd, Fe
          !      '4' -> assigned to elemental components associated with CaCO3; Cd
          !      '5' -> assigned to elemental components associated with opal; Ge
          !      '6' -> assigned to elemental components associated with det; Li
          !      '7' -> assigned to particle-reactive scavenged elements; 231Pa, 230Th, Fe
          loc_sed_ave = SUM(int_focnsed_timeslice(is,:,:))/int_t_timeslice/loc_ocn_tot_A
          write(unit=out,fmt='(A13,A16,A3,f10.3,A15,A5,E15.7,A9)',iostat=ios) &
               & ' Bottom flux ',string_sed(is),' : ', &
               & conv_mol_umol*loc_sed_ave/conv_m2_cm2, &
               & ' umol cm-2 yr-1', &
               & ' <-> ', &
               & loc_ocn_tot_A*loc_sed_ave, &
               & ' mol yr-1'
          call check_iostat(ios,__LINE__,__FILE__)
       case (n_itype_min:n_itype_max)
          ! (isotope tracers types)
          loc_tot  = SUM(int_focnsed_timeslice(sed_dep(is),:,:))/int_t_timeslice/loc_ocn_tot_A
          loc_frac = SUM(int_focnsed_timeslice(is,:,:))/int_t_timeslice/loc_ocn_tot_A
          loc_standard = const_standards(sed_type(is))
          loc_sed_ave = fun_calc_isotope_delta(loc_tot,loc_frac,loc_standard,.FALSE.,const_nulliso)
          write(unit=out,fmt='(A13,A16,A3,f10.3,A10)',iostat=ios) &
               & ' Bottom flux ',string_sed(is),' : ', &
               & loc_sed_ave, &
               & ' o/oo     '
          call check_iostat(ios,__LINE__,__FILE__)
       end SELECT
    END DO
    ! ---------------------------------------------------------------- !
    ! SURFACE EXPORT & SEDIMENT DEPOSITION (RAIN) FLUX SUMMARY
    ! ---------------------------------------------------------------- !
    Write(unit=out,fmt=*) ' '
    Write(unit=out,fmt=*) '------------------------------'
    Write(unit=out,fmt=*) 'SURFACE EXPORT & SEDIMENT DEPOSITION (RAIN) FLUX SUMMARY'
    ! ---------------------------------------------------------------- ! POC, CaCO3 export and rain
    if (sed_select(is_POC) .AND. sed_select(is_CaCO3)) then
       Write(unit=out,fmt=*) ' '
       write(unit=out,fmt='(A32,e15.7,A12,f7.3,A9)',iostat=ios) &
            & ' Total POC export             : ', &
            & SUM(int_bio_settle_timeslice(is_POC,:,:,n_k))/int_t_timeslice, &
            & ' mol yr-1 = ', &
            & 1.0E-12*conv_C_mol_kg*SUM(int_bio_settle_timeslice(is_POC,:,:,n_k))/int_t_timeslice, &
            & ' PgC yr-1'
       call check_iostat(ios,__LINE__,__FILE__)
       write(unit=out,fmt='(A32,e15.7,A12,f7.3,A9)',iostat=ios) &
            & ' Total CaCO3 export           : ', &
            & SUM(int_bio_settle_timeslice(is_CaCO3,:,:,n_k))/int_t_timeslice, &
            & ' mol yr-1 = ', &
            & 1.0E-12*conv_CaCO3_mol_kgC*SUM(int_bio_settle_timeslice(is_CaCO3,:,:,n_k))/int_t_timeslice, &
            & ' PgC yr-1'
       call check_iostat(ios,__LINE__,__FILE__)
       Write(unit=out,fmt=*) ' '
       write(unit=out,fmt='(A32,e15.7,A12,f7.3,A9)',iostat=ios) &
            & ' Total POC seafloor rain      : ', &
            & SUM(int_focnsed_timeslice(is_POC,:,:))/int_t_timeslice, &
            & ' mol yr-1 = ', &
            & 1.0E-12*conv_C_mol_kg*SUM(int_focnsed_timeslice(is_POC,:,:))/int_t_timeslice, &
            & ' PgC yr-1'
       call check_iostat(ios,__LINE__,__FILE__)
       write(unit=out,fmt='(A32,e15.7,A12,f7.3,A9)',iostat=ios) &
            & ' Total CaCO3 seafloor rain    : ', &
            & SUM(int_focnsed_timeslice(is_CaCO3,:,:))/int_t_timeslice, &
            & ' mol yr-1 = ', &
            & 1.0E-12*conv_CaCO3_mol_kgC*SUM(int_focnsed_timeslice(is_CaCO3,:,:))/int_t_timeslice, &
            & ' PgC yr-1'
    end if
    ! ---------------------------------------------------------------- ! CaCO3/POC export and rain
    if (sed_select(is_POC) .AND. sed_select(is_CaCO3)) then
       Write(unit=out,fmt=*) ' '
       loc_tot = SUM(int_bio_settle_timeslice(is_POC,:,:,n_k))
       IF (loc_tot > const_real_nullsmall) THEN
          write(unit=out,fmt='(A32,f7.3)',iostat=ios) &
               & ' Mean export CaCO3/POC        : ',            &
               & SUM(int_bio_settle_timeslice(is_CaCO3,:,:,n_k))/loc_tot
       end if
       loc_tot = SUM(int_focnsed_timeslice(is_POC,:,:))
       IF (loc_tot > const_real_nullsmall) THEN
          write(unit=out,fmt='(A32,f7.3)',iostat=ios) &
               & ' Mean seafloor rain CaCO3/POC : ',          &
               & SUM(int_focnsed_timeslice(is_CaCO3,:,:))/loc_tot
       end if
    end if
    ! ---------------------------------------------------------------- ! frac2
    ! NOTE: weight frac with the POC flux
    if (sed_select(is_POC)) then
       Write(unit=out,fmt=*) ' '
       loc_tot = SUM(int_bio_settle_timeslice(is_POC,:,:,n_k))
       IF (loc_tot > const_real_nullsmall) THEN
          write(unit=out,fmt='(A32,f7.3)',iostat=ios) &
               & ' Mean export POC frac2        : ',            &
               & SUM(int_bio_settle_timeslice(is_POC_frac2,:,:,n_k)*int_bio_settle_timeslice(is_POC,:,:,n_k))/loc_tot
       end if
       loc_tot = SUM(int_focnsed_timeslice(is_POC,:,:))
       IF (loc_tot > const_real_nullsmall) THEN
          write(unit=out,fmt='(A32,f7.3)',iostat=ios) &
               & ' Mean seafloor rain POC frac2 : ',          &
               & SUM(int_focnsed_timeslice(is_POC_frac2,:,:)*int_focnsed_timeslice(is_POC,:,:))/loc_tot
       end if
    end if
    ! ---------------------------------------------------------------- ! C/P export and rain
    IF (sed_select(is_POP)) THEN
       Write(unit=out,fmt=*) ' '
       loc_tot = SUM(int_bio_settle_timeslice(is_POP,:,:,n_k))
       IF (loc_tot > const_real_nullsmall) THEN
          write(unit=out,fmt='(A32,f7.3)',iostat=ios) &
               & ' Mean export POM C/P          : ',            &
               & SUM(int_bio_settle_timeslice(is_POC,:,:,n_k))/loc_tot
       end if
       loc_tot = SUM(int_focnsed_timeslice(is_POP,:,:))
       IF (loc_tot > const_real_nullsmall) THEN
          write(unit=out,fmt='(A32,f7.3)',iostat=ios) &
               & ' Mena seafloor rain POM C/P   : ',          &
               & SUM(int_focnsed_timeslice(is_POC,:,:))/loc_tot
       end if
    end if
    ! ---------------------------------------------------------------- !
    ! END
    ! ---------------------------------------------------------------- !
    Write(unit=out,fmt=*) ' '
    Write(unit=out,fmt=*) '=========================='
    ! *** save data - CLOSE FILE ***
    call check_iostat(ios,__LINE__,__FILE__)
    CLOSE(unit=out)
    ! ---------------------------------------------------------------- !
  END SUBROUTINE sub_data_save_global_av
  ! ****************************************************************************************************************************** !
  

  ! ****************************************************************************************************************************** !
  ! RUN-TIME REPORTING
  SUBROUTINE sub_echo_runtimehead()
    ! -------------------------------------------------------- !
    ! DUMMY ARGUMENTS
    ! -------------------------------------------------------- !
    ! -------------------------------------------------------- !
    ! DEFINE LOCAL VARIABLES
    ! -------------------------------------------------------- !
    ! -------------------------------------------------------- !
    ! INITIALIZE LOCAL VARIABLES
    ! -------------------------------------------------------- !
    ! -------------------------------------------------------- !
    ! PRINT HEADER
    ! -------------------------------------------------------- !
    ! NOTE: once printed, reset par_misc_t_echo_header to .false. so it is only printed before the first data line
    !       (unless set elsewhere to repeat the header line)
    if (par_misc_t_echo_header) then
          print*,' '
          if (goldstein_jsf < n_j) then
             if (.NOT. (ocn_select(io_DIC) .AND. ocn_select(io_ALK))) then
                PRINT'(A3,A12,A3,A12,A10,A3,4A10)', &
                     & ' > ',          &
                     & '  model year', &
                     & ' | ',          &
                     & '            ', &
                     & '   SAT(oC)', &
                     & ' | ',          &
                     & '  AMOC(Sv)', &
                     & '    ice(%)', &
                     & '   SST(oC)', &
                     & '  SSS(PSU)'
             elseif (ocn_select(io_PO4) .AND. ocn_select(io_O2) .AND. flag_sedgem) then
                PRINT'(A3,A12,A3,A12,A10,A3,4A10,A3,2A8,A3,A10,A14,A3,A12)', &
                     & ' > ',          &
                     & '  model year', &
                     & ' | ',          &
                     & '  pCO2(uatm)', &
                     & '   SAT(oC)', &
                     & ' | ',          &
                     & '  AMOC(Sv)', &
                     & '    ice(%)', &
                     & '   SST(oC)', &
                     & '  SSS(PSU)', &
                     & ' | ',           &
                     & '      pH', &
                     & '  OHMEGA', &
                     & ' | ',           &
                     & '  [O2](uM)', &
                     & '  fPOC(PgC/yr)', &
                     & ' | ',           &
                     & '  CaCO3(wt%)'
             elseif (flag_sedgem) then
                PRINT'(A3,A12,A3,A12,A10,A3,4A10,A3,2A8,A3,A12)', &
                     & ' > ',          &
                     & '  model year', &
                     & ' | ',          &
                     & '  pCO2(uatm)', &
                     & '   SAT(oC)', &
                     & ' | ',          &
                     & '  AMOC(Sv)', &
                     & '    ice(%)', &
                     & '   SST(oC)', &
                     & '  SSS(PSU)', &
                     & ' | ',           &
                     & '      pH', &
                     & '  OHMEGA', &
                     & ' | ',           &
                     & '  CaCO3(wt%)'
             elseif (ocn_select(io_PO4) .AND. ocn_select(io_O2)) then
                PRINT'(A3,A12,A3,A12,A10,A3,4A10,A3,2A8,A3,A10,A14)', &
                     & ' > ',          &
                     & '  model year', &
                     & ' | ',          &
                     & '  pCO2(uatm)', &
                     & '   SAT(oC)', &
                     & ' | ',          &
                     & '  AMOC(Sv)', &
                     & '    ice(%)', &
                     & '   SST(oC)', &
                     & '  SSS(PSU)', &
                     & ' | ',           &
                     & '      pH', &
                     & '  OHMEGA', &
                     & ' | ',           &
                     & '  [O2](uM)', &
                     & '  fPOC(PgC/yr)'
             else
                PRINT'(A3,A12,A3,A12,A10,A3,4A10,A3,2A8)', &
                     & ' > ',          &
                     & '  model year', &
                     & ' | ',          &
                     & '  pCO2(uatm)', &
                     & '   SAT(oC)', &
                     & ' | ',          &
                     & '  AMOC(Sv)', &
                     & '    ice(%)', &
                     & '   SST(oC)', &
                     & '  SSS(PSU)', &
                     & ' | ',           &
                     & '      pH', &
                     & '  OHMEGA'
             end if
          else
             if (.NOT. (ocn_select(io_DIC) .AND. ocn_select(io_ALK))) then
                PRINT'(A3,A12,A3,A12,A10,A3,3A10)', &
                     & ' > ',          &
                     & '  model year', &
                     & ' | ',          &
                     & '            ', &
                     & '   SAT(oC)', &
                     & ' | ',          &
                     & '    ice(%)', &
                     & '   SST(oC)', &
                     & '  SSS(PSU)'
             elseif (ocn_select(io_PO4) .AND. ocn_select(io_O2) .AND. flag_sedgem) then
                PRINT'(A3,A12,A3,A12,A10,A3,3A10,A3,2A8,A3,A10,A14,A3,A12)', &
                     & ' > ',          &
                     & '  model year', &
                     & ' | ',          &
                     & '  pCO2(uatm)', &
                     & '   SAT(oC)', &
                     & ' | ',          &
                     & '    ice(%)', &
                     & '   SST(oC)', &
                     & '  SSS(PSU)', &
                     & ' | ',           &
                     & '      pH', &
                     & '  OHMEGA', &
                     & ' | ',           &
                     & '  [O2](uM)', &
                     & '  fPOC(PgC/yr)', &
                     & ' | ',           &
                     & '  CaCO3(wt%)'
             elseif (flag_sedgem) then
                PRINT'(A3,A12,A3,A12,A10,A3,3A10,A3,2A8,A3,A12)', &
                     & ' > ',          &
                     & '  model year', &
                     & ' | ',          &
                     & '  pCO2(uatm)', &
                     & '   SAT(oC)', &
                     & ' | ',          &
                     & '    ice(%)', &
                     & '   SST(oC)', &
                     & '  SSS(PSU)', &
                     & ' | ',           &
                     & '      pH', &
                     & '  OHMEGA', &
                     & ' | ',           &
                     & '  CaCO3(wt%)'
             elseif (ocn_select(io_PO4) .AND. ocn_select(io_O2)) then
                PRINT'(A3,A12,A3,A12,A10,A3,3A10,A3,2A8,A3,A10,A14)', &
                     & ' > ',          &
                     & '  model year', &
                     & ' | ',          &
                     & '  pCO2(uatm)', &
                     & '   SAT(oC)', &
                     & ' | ',          &
                     & '    ice(%)', &
                     & '   SST(oC)', &
                     & '  SSS(PSU)', &
                     & ' | ',           &
                     & '      pH', &
                     & '  OHMEGA', &
                     & ' | ',           &
                     & '  [O2](uM)', &
                     & '  fPOC(PgC/yr)'
             else
                PRINT'(A3,A12,A3,A12,A10,A3,3A10,A3,2A8)', &
                     & ' > ',          &
                     & '  model year', &
                     & ' | ',          &
                     & '  pCO2(uatm)', &
                     & '   SAT(oC)', &
                     & ' | ',          &
                     & '    ice(%)', &
                     & '   SST(oC)', &
                     & '  SSS(PSU)', &
                     & ' | ',           &
                     & '      pH', &
                     & '  OHMEGA'
             end if
          end if
       print*,' '
       par_misc_t_echo_header = .FALSE.
    end if
    ! -------------------------------------------------------- !
    ! END
    ! -------------------------------------------------------- !
     END SUBROUTINE sub_echo_runtimehead
  ! ****************************************************************************************************************************** !


  ! ****************************************************************************************************************************** !
  ! RUN-TIME REPORTING
  SUBROUTINE sub_echo_runtimedata(dum_yr)
    ! -------------------------------------------------------- !
    ! DUMMY ARGUMENTS
    ! -------------------------------------------------------- !
    REAL,INTENT(in)::dum_yr
    ! -------------------------------------------------------- !
    ! DEFINE LOCAL VARIABLES
    ! -------------------------------------------------------- !
    real::loc_opsi_scale
    ! -------------------------------------------------------- !
    ! INITIALIZE LOCAL VARIABLES
    ! -------------------------------------------------------- !
    loc_opsi_scale = goldstein_dsc*goldstein_usc*const_rEarth*1.0E-6 ! local opsi conversion constant
    ! -------------------------------------------------------- !
    ! PRINT DATA!
    ! -------------------------------------------------------- !
    if (goldstein_jsf < n_j) then
       if (.NOT. (ocn_select(io_DIC) .AND. ocn_select(io_ALK))) then
          PRINT'(A3,F12.1,A3,A12,F10.3,A3,4F10.3)', &
               & ' > ', &
               & dum_yr, &
               & ' | ', &
               & '            ', &
               & int_ocnatm_sig(ia_T), &
               & ' | ', &
               & loc_opsi_scale*int_misc_opsia_max_sig, &
               & 100.0*int_misc_seaice_sig/SUM(phys_ocn(ipo_A,:,:,n_k)), &
               & int_ocn_sur_sig(io_T) - const_zeroC, &
               & int_ocn_sur_sig(io_S)
       elseif (ocn_select(io_PO4) .AND. ocn_select(io_O2) .AND. flag_sedgem) then
          PRINT'(A3,F12.1,A3,F12.3,F10.3,A3,4F10.3,A3,2F8.3,A3,F10.3,F14.3,A3,F12.3)', &
               & ' > ', &
               & dum_yr, &
               & ' | ', &
               & 1.0E6*int_ocnatm_sig(ia_pCO2), &
               & int_ocnatm_sig(ia_T), &
               & ' | ', &
               & loc_opsi_scale*int_misc_opsia_max_sig, &
               & 100.0*int_misc_seaice_sig/SUM(phys_ocn(ipo_A,:,:,n_k)), &
               & int_ocn_sur_sig(io_T) - const_zeroC, &
               & int_ocn_sur_sig(io_S), &
               & ' | ', &
               & int_carb_opn_sig(ic_pHsws), &
               & int_carb_opn_sig(ic_ohm_cal), &
               & ' | ', &
               & 1.0E6*int_ocn_sig(io_O2), &
               & 12.0E-15*int_fexport_sig(is_POC), &
               & ' | ', &
               & int_ocnsed_sig(is_CaCO3)
       elseif (flag_sedgem) then
          PRINT'(A3,F12.1,A3,F12.3,F10.3,A3,4F10.3,A3,2F8.3,A3,F12.3)', &
               & ' > ', &
               & dum_yr, &
               & ' | ', &
               & 1.0E6*int_ocnatm_sig(ia_pCO2), &
               & int_ocnatm_sig(ia_T), &
               & ' | ', &
               & loc_opsi_scale*int_misc_opsia_max_sig, &
               & 100.0*int_misc_seaice_sig/SUM(phys_ocn(ipo_A,:,:,n_k)), &
               & int_ocn_sur_sig(io_T) - const_zeroC, &
               & int_ocn_sur_sig(io_S), &
               & ' | ', &
               & int_carb_opn_sig(ic_pHsws), &
               & int_carb_opn_sig(ic_ohm_cal), &
               & ' | ', &
               & int_ocnsed_sig(is_CaCO3)
       elseif (ocn_select(io_PO4) .AND. ocn_select(io_O2)) then
          PRINT'(A3,F12.1,A3,F12.3,F10.3,A3,4F10.3,A3,2F8.3,A3,F10.3,F14.3)', &
               & ' > ', &
               & dum_yr, &
               & ' | ', &
               & 1.0E6*int_ocnatm_sig(ia_pCO2), &
               & int_ocnatm_sig(ia_T), &
               & ' | ', &
               & loc_opsi_scale*int_misc_opsia_max_sig, &
               & 100.0*int_misc_seaice_sig/SUM(phys_ocn(ipo_A,:,:,n_k)), &
               & int_ocn_sur_sig(io_T) - const_zeroC, &
               & int_ocn_sur_sig(io_S), &
               & ' | ', &
               & int_carb_opn_sig(ic_pHsws), &
               & int_carb_opn_sig(ic_ohm_cal), &
               & ' | ', &
               & 1.0E6*int_ocn_sig(io_O2), &
               & 12.0E-15*int_fexport_sig(is_POC)
       else
          PRINT'(A3,F12.1,A3,F12.3,F10.3,A3,4F10.3,A3,2F8.3)', &
               & ' > ', &
               & dum_yr, &
               & ' | ', &
               & 1.0E6*int_ocnatm_sig(ia_pCO2), &
               & int_ocnatm_sig(ia_T), &
               & ' | ', &
               & loc_opsi_scale*int_misc_opsia_max_sig, &
               & 100.0*int_misc_seaice_sig/SUM(phys_ocn(ipo_A,:,:,n_k)), &
               & int_ocn_sur_sig(io_T) - const_zeroC, &
               & int_ocn_sur_sig(io_S), &
               & ' | ', &
               & int_carb_opn_sig(ic_pHsws), &
               & int_carb_opn_sig(ic_ohm_cal)
       end if
    else
       if (.NOT. (ocn_select(io_DIC) .AND. ocn_select(io_ALK))) then
          PRINT'(A3,F12.1,A3,A12,F10.3,A3,3F10.3)', &
               & ' > ', &
               & dum_yr, &
               & ' | ', &
               & '            ', &
               & int_ocnatm_sig(ia_T), &
               & ' | ', &
               & 100.0*int_misc_seaice_sig/SUM(phys_ocn(ipo_A,:,:,n_k)), &
               & int_ocn_sur_sig(io_T) - const_zeroC, &
               & int_ocn_sur_sig(io_S)
       elseif (ocn_select(io_PO4) .AND. ocn_select(io_O2) .AND. flag_sedgem) then
          PRINT'(A3,F12.1,A3,F12.3,F10.3,A3,3F10.3,A3,2F8.3,A3,F10.3,F14.3,A3,F12.3)', &
               & ' > ', &
               & dum_yr, &
               & ' | ', &
               & 1.0E6*int_ocnatm_sig(ia_pCO2), &
               & int_ocnatm_sig(ia_T), &
               & ' | ', &
               & 100.0*int_misc_seaice_sig/SUM(phys_ocn(ipo_A,:,:,n_k)), &
               & int_ocn_sur_sig(io_T) - const_zeroC, &
               & int_ocn_sur_sig(io_S), &
               & ' | ', &
               & int_carb_opn_sig(ic_pHsws), &
               & int_carb_opn_sig(ic_ohm_cal), &
               & ' | ', &
               & 1.0E6*int_ocn_sig(io_O2), &
               & 12.0E-15*int_fexport_sig(is_POC), &
               & ' | ', &
               & int_ocnsed_sig(is_CaCO3)
       elseif (flag_sedgem) then
          PRINT'(A3,F12.1,A3,F12.3,F10.3,A3,3F10.3,A3,2F8.3,A3,F12.3)', &
               & ' > ', &
               & dum_yr, &
               & ' | ', &
               & 1.0E6*int_ocnatm_sig(ia_pCO2), &
               & int_ocnatm_sig(ia_T), &
               & ' | ', &
               & 100.0*int_misc_seaice_sig/SUM(phys_ocn(ipo_A,:,:,n_k)), &
               & int_ocn_sur_sig(io_T) - const_zeroC, &
               & int_ocn_sur_sig(io_S), &
               & ' | ', &
               & int_carb_opn_sig(ic_pHsws), &
               & int_carb_opn_sig(ic_ohm_cal), &
               & ' | ', &
               & int_ocnsed_sig(is_CaCO3)
       elseif (ocn_select(io_PO4) .AND. ocn_select(io_O2)) then
          PRINT'(A3,F12.1,A3,F12.3,F10.3,A3,3F10.3,A3,2F8.3,A3,F10.3,F14.3)', &
               & ' > ', &
               & dum_yr, &
               & ' | ', &
               & 1.0E6*int_ocnatm_sig(ia_pCO2), &
               & int_ocnatm_sig(ia_T), &
               & ' | ', &
               & 100.0*int_misc_seaice_sig/SUM(phys_ocn(ipo_A,:,:,n_k)), &
               & int_ocn_sur_sig(io_T) - const_zeroC, &
               & int_ocn_sur_sig(io_S), &
               & ' | ', &
               & int_carb_opn_sig(ic_pHsws), &
               & int_carb_opn_sig(ic_ohm_cal), &
               & ' | ', &
               & 1.0E6*int_ocn_sig(io_O2), &
               & 12.0E-15*int_fexport_sig(is_POC)
       else
          PRINT'(A3,F12.1,A3,F12.3,F10.3,A3,3F10.3,A3,2F8.3)', &
               & ' > ', &
               & dum_yr, &
               & ' | ', &
               & 1.0E6*int_ocnatm_sig(ia_pCO2), &
               & int_ocnatm_sig(ia_T), &
               & ' | ', &
               & 100.0*int_misc_seaice_sig/SUM(phys_ocn(ipo_A,:,:,n_k)), &
               & int_ocn_sur_sig(io_T) - const_zeroC, &
               & int_ocn_sur_sig(io_S), &
               & ' | ', &
               & int_carb_opn_sig(ic_pHsws), &
               & int_carb_opn_sig(ic_ohm_cal)
       end if
       end if
    ! -------------------------------------------------------- !
    ! END
    ! -------------------------------------------------------- !
     END SUBROUTINE sub_echo_runtimedata
  ! ****************************************************************************************************************************** !

     
  ! ****************************************************************************************************************************** !
  ! ERROR REPORTING
  SUBROUTINE sub_echo_runtimeerrs(dum_yr)
    ! -------------------------------------------------------- !
    ! DUMMY ARGUMENTS
    ! -------------------------------------------------------- !
    REAL,INTENT(in)::dum_yr
    ! -------------------------------------------------------- !
    ! DEFINE LOCAL VARIABLES
    ! -------------------------------------------------------- !
    integer::loc_sum_derr_pH
    integer::loc_sum_derr_it
    ! -------------------------------------------------------- !
    ! INITIALIZE LOCAL VARIABLES
    ! -------------------------------------------------------- !
    loc_sum_derr_pH = int(sum(diag_carb_derr_pH(:,:,:)))
    loc_sum_derr_it = int(sum(diag_carb_derr_it(:,:,:)))
    ! -------------------------------------------------------- !
    ! ASSESS ERRORS!
    ! -------------------------------------------------------- !
    if (loc_sum_derr_pH > 0) then
       ! write message
!!$       PRINT'(A5,F10.1,A100)', &
!!$            & ' >>> ', &
!!$            & dum_yr, &
!!$            & ' WARNING: One or more grid points have failed to solve for pH since the last time-series save point.'
       PRINT'(A5,A10,I6,A48)', &
            & ' >>> ', &
            & ' WARNING: ', &
            & loc_sum_derr_pH, &
            & ' failures to solve for pH in this time interval.'
       ! reset array
       diag_carb_derr_pH(:,:,:) = 0.0
    end if
    if (loc_sum_derr_it > 0) then
       ! write message
!!$       PRINT'(A5,F10.1,A136)', &
!!$            & ' >>> ', &
!!$            & dum_yr, &
!!$            & ' WARNING: One or more grid points have required an excessive number of iterations to solve for pH '// &
!!$            & 'since the last time-series save point.'
       PRINT'(A5,A10,I6,A98)', &
            & ' >>> ', &
            & ' WARNING: ', &
            & loc_sum_derr_it, &
            & ' times an excessive number of iterations have been required to solve for pH in this time interval.'
       ! reset array
       diag_carb_derr_it(:,:,:) = 0.0
    end if
    ! -------------------------------------------------------- !
    ! END
    ! -------------------------------------------------------- !
  END SUBROUTINE sub_echo_runtimeerrs
  ! ****************************************************************************************************************************** !

  
  ! ****************************************************************************************************************************** !
  ! RUN-TIME REPORTING
  SUBROUTINE sub_echo_runtime(dum_yr,dum_opsi_scale,dum_opsia_minmax,dum_sfcatm1,dum_gemlite)
    ! dummy arguments
    REAL,INTENT(in)::dum_yr
    REAL,INTENT(in)::dum_opsi_scale
    REAL,DIMENSION(2),INTENT(in)::dum_opsia_minmax
    REAL,DIMENSION(n_atm,n_i,n_j),INTENT(in)::dum_sfcatm1
    logical,intent(in)::dum_gemlite                                     ! in GEMlite phase of cycle?
    ! local variables
    real::loc_tot,loc_frac,loc_standard
    real::loc_ocn_tot_M,loc_ocn_tot_A,loc_ocnatm_tot_A
    real::loc_pCO2
    ! calculate local constants
    ! total ocean mass
    loc_ocn_tot_M = sum(phys_ocn(ipo_M,:,:,:))
    ! total ocean surface area (ice-free)
    loc_ocn_tot_A = sum((1.0 - phys_ocnatm(ipoa_seaice,:,:))*phys_ocn(ipo_A,:,:,n_k))
    ! total ocean-atmosphere interface area
    loc_ocnatm_tot_A = sum(phys_ocnatm(ipoa_A,:,:))
    ! calculate local isotopic variables
    loc_tot  = SUM(phys_ocnatm(ipoa_A,:,:)*dum_sfcatm1(ia_pCO2,:,:))/loc_ocnatm_tot_A
    loc_frac = SUM(phys_ocnatm(ipoa_A,:,:)*dum_sfcatm1(ia_pCO2_13C,:,:))/loc_ocnatm_tot_A
    loc_standard = const_standards(atm_type(ia_pCO2_13C))
    if (loc_frac < const_real_nullsmall) then
       loc_frac = fun_calc_isotope_fraction(0.0,loc_standard)*loc_tot
    end if

    ! *** echo run-time ***
    if (ocn_select(io_DIC) .AND. ocn_select(io_ALK)) then
       select case (fname_topo)
       case ('worbe2', 'worjh2', 'worjh4', 'worlg2', 'worlg4', 'wv2jh2', 'wv3jh2', 'worri4', 'p_worbe2', 'p_worjh2')
          ! print header (if necessary)
          ! NOTE: once printed, reset par_misc_t_echo_header to .false. so it is only printed before the first data line
          !       (unless set elsewhere to repeat the header line)
          if (par_misc_t_echo_header) then
             print*,' '
             ! ### MAKE MODIFICATIONS TO SCREEN PRINTING INFORMATION HERE ####################################################### !
             PRINT'(A5,A11,A3,A11,A9,A3,A9,A8,A8,A8,A3,A11,A11)', &
                  & '    ',      &
                  & ' model year', &
                  & '  *',         &
                  & ' pCO2(uatm)', &
                  & '   d13CO2',   &
                  & '  *',         &
                  & '  AMO(Sv)',   &
                  & '  ice(%)',    &
                  & '   <SST>',    &
                  & '   <SSS>',    &
                  & '  *',         &
                  & '  <DIC>(uM)', &
                  & '  <ALK>(uM)'
             print*,' '
             par_misc_t_echo_header = .FALSE.
          end if
          ! calculate local variables
          loc_pCO2 = conv_mol_umol*SUM(phys_ocnatm(ipoa_A,:,:)*dum_sfcatm1(ia_pCO2,:,:))/loc_ocnatm_tot_A
          ! print values
          if (dum_gemlite) then
             PRINT'(A5,F11.2,3X,F11.3,F9.3,3X,F9.3,F8.3,F8.3,F8.3,3X,F11.3,F11.3)', &
                  & ' #G# ', &
                  & dum_yr, &
                  & loc_pCO2, &
                  & fun_calc_isotope_delta(loc_tot,loc_frac,loc_standard,.FALSE.,const_nulliso), &
                  & dum_opsi_scale*dum_opsia_minmax(2), &
                  & 100.0*(1.0/SUM(phys_ocn(ipo_A,:,:,n_k)))*SUM(phys_ocn(ipo_A,:,:,n_k)*phys_ocnatm(ipoa_seaice,:,:)), &
                  & SUM((1.0 - phys_ocnatm(ipoa_seaice,:,:))*phys_ocn(ipo_A,:,:,n_k)*ocn(io_T,:,:,n_k))/loc_ocn_tot_A - &
                  & const_zeroC, &
                  & SUM((1.0 - phys_ocnatm(ipoa_seaice,:,:))*phys_ocn(ipo_A,:,:,n_k)*ocn(io_S,:,:,n_k))/loc_ocn_tot_A, &
                  & conv_mol_umol*SUM(phys_ocn(ipo_M,:,:,:)*ocn(io_DIC,:,:,:))/loc_ocn_tot_M, &
                  & conv_mol_umol*SUM(phys_ocn(ipo_M,:,:,:)*ocn(io_ALK,:,:,:))/loc_ocn_tot_M
          else
             PRINT'(A5,F11.2,3X,F11.3,F9.3,3X,F9.3,F8.3,F8.3,F8.3,3X,F11.3,F11.3)', &
                  & ' $N$ ', &
                  & dum_yr, &
                  & loc_pCO2, &
                  & fun_calc_isotope_delta(loc_tot,loc_frac,loc_standard,.FALSE.,const_nulliso), &
                  & dum_opsi_scale*dum_opsia_minmax(2), &
                  & 100.0*(1.0/SUM(phys_ocn(ipo_A,:,:,n_k)))*SUM(phys_ocn(ipo_A,:,:,n_k)*phys_ocnatm(ipoa_seaice,:,:)), &
                  & SUM((1.0 - phys_ocnatm(ipoa_seaice,:,:))*phys_ocn(ipo_A,:,:,n_k)*ocn(io_T,:,:,n_k))/loc_ocn_tot_A - &
                  & const_zeroC, &
                  & SUM((1.0 - phys_ocnatm(ipoa_seaice,:,:))*phys_ocn(ipo_A,:,:,n_k)*ocn(io_S,:,:,n_k))/loc_ocn_tot_A, &
                  & conv_mol_umol*SUM(phys_ocn(ipo_M,:,:,:)*ocn(io_DIC,:,:,:))/loc_ocn_tot_M, &
                  & conv_mol_umol*SUM(phys_ocn(ipo_M,:,:,:)*ocn(io_ALK,:,:,:))/loc_ocn_tot_M
          endif
          ! ###################################################################################################################### !
       case default
          ! print header (if necessary)
          if (par_misc_t_echo_header) then
             print*,' '
             ! ### MAKE MODIFICATIONS TO SCREEN PRINTING INFORMATION HERE ####################################################### !
             PRINT'(A5,A11,A3,A11,A9,A3,A8,A8,A8,A3,A11,A11)', &
                  & '    ',      &
                  & ' model year', &
                  & '  *',         &
                  & ' pCO2(uatm)', &
                  & '   d13CO2',   &
                  & '  *',         &
                  & '  ice(%)',    &
                  & '   <SST>',    &
                  & '   <SSS>',    &
                  & '  *',         &
                  & '  <DIC>(uM)', &
                  & '  <ALK>(uM)'
             print*,' '
             par_misc_t_echo_header = .FALSE.
          end if
          ! calculate local variables
          loc_pCO2 = conv_mol_umol*SUM(phys_ocnatm(ipoa_A,:,:)*dum_sfcatm1(ia_pCO2,:,:))/loc_ocnatm_tot_A
          ! print values
          if (dum_gemlite) then
             PRINT'(A5,F11.2,3X,F11.3,F9.3,3X,F8.3,F8.3,F8.3,3X,F11.3,F11.3)', &
                  & ' #G# ', &
                  & dum_yr, &
                  & loc_pCO2, &
                  & fun_calc_isotope_delta(loc_tot,loc_frac,loc_standard,.FALSE.,const_nulliso), &
                  & 100.0*(1.0/SUM(phys_ocn(ipo_A,:,:,n_k)))*SUM(phys_ocn(ipo_A,:,:,n_k)*phys_ocnatm(ipoa_seaice,:,:)), &
                  & SUM((1.0 - phys_ocnatm(ipoa_seaice,:,:))*phys_ocn(ipo_A,:,:,n_k)*ocn(io_T,:,:,n_k))/loc_ocn_tot_A - &
                  & const_zeroC, &
                  & SUM((1.0 - phys_ocnatm(ipoa_seaice,:,:))*phys_ocn(ipo_A,:,:,n_k)*ocn(io_S,:,:,n_k))/loc_ocn_tot_A, &
                  & conv_mol_umol*SUM(phys_ocn(ipo_M,:,:,:)*ocn(io_DIC,:,:,:))/loc_ocn_tot_M, &
                  & conv_mol_umol*SUM(phys_ocn(ipo_M,:,:,:)*ocn(io_ALK,:,:,:))/loc_ocn_tot_M
          else
             PRINT'(A5,F11.2,3X,F11.3,F9.3,3X,F8.3,F8.3,F8.3,3X,F11.3,F11.3)', &
                  & ' $N$ ', &
                  & dum_yr, &
                  & loc_pCO2, &
                  & fun_calc_isotope_delta(loc_tot,loc_frac,loc_standard,.FALSE.,const_nulliso), &
                  & 100.0*(1.0/SUM(phys_ocn(ipo_A,:,:,n_k)))*SUM(phys_ocn(ipo_A,:,:,n_k)*phys_ocnatm(ipoa_seaice,:,:)), &
                  & SUM((1.0 - phys_ocnatm(ipoa_seaice,:,:))*phys_ocn(ipo_A,:,:,n_k)*ocn(io_T,:,:,n_k))/loc_ocn_tot_A - &
                  & const_zeroC, &
                  & SUM((1.0 - phys_ocnatm(ipoa_seaice,:,:))*phys_ocn(ipo_A,:,:,n_k)*ocn(io_S,:,:,n_k))/loc_ocn_tot_A, &
                  & conv_mol_umol*SUM(phys_ocn(ipo_M,:,:,:)*ocn(io_DIC,:,:,:))/loc_ocn_tot_M, &
                  & conv_mol_umol*SUM(phys_ocn(ipo_M,:,:,:)*ocn(io_ALK,:,:,:))/loc_ocn_tot_M
          endif
          ! ###################################################################################################################### !
       end select
    else
       select case (fname_topo)
       case ('worbe2', 'worjh2', 'worjh4', 'worlg2', 'worlg4', 'wv2jh2', 'wv3jh2', 'worri4', 'p_worbe2', 'p_worjh2')
          if (par_misc_t_echo_header) then
             print*,' '
             ! ### MAKE MODIFICATIONS TO SCREEN PRINTING INFORMATION HERE ######################################################## !
             PRINT'(A5,A11,A3,A9,A8,A8,A8)', &
                  & '    ',      &
                  & ' model year', &
                  & '  *',         &
                  & '  AMO(Sv)',   &
                  & '  ice(%)',    &
                  & '   <SST>',    &
                  & '   <SSS>'
             print*,' '
             par_misc_t_echo_header = .FALSE.
          end if
          PRINT'(A5,F11.2,3X,F9.3,F8.3,F8.3,F8.3)', &
               & ' *** ', &
               & dum_yr, &
               & dum_opsi_scale*dum_opsia_minmax(2), &
               & 100.0*(1.0/SUM(phys_ocn(ipo_A,:,:,n_k)))*SUM(phys_ocn(ipo_A,:,:,n_k)*phys_ocnatm(ipoa_seaice,:,:)), &
               & SUM((1.0 - phys_ocnatm(ipoa_seaice,:,:))*phys_ocn(ipo_A,:,:,n_k)*ocn(io_T,:,:,n_k))/loc_ocn_tot_A - const_zeroC, &
               & SUM((1.0 - phys_ocnatm(ipoa_seaice,:,:))*phys_ocn(ipo_A,:,:,n_k)*ocn(io_S,:,:,n_k))/loc_ocn_tot_A
          ! ###################################################################################################################### !
       case default
          if (par_misc_t_echo_header) then
             print*,' '
             ! ### MAKE MODIFICATIONS TO SCREEN PRINTING INFORMATION HERE ######################################################## !
             PRINT'(A5,A11,A3,A8,A8,A8)', &
                  & '    ',      &
                  & ' model year', &
                  & '  *',         &
                  & '  ice(%)',    &
                  & '   <SST>',    &
                  & '   <SSS>'
             print*,' '
             par_misc_t_echo_header = .FALSE.
          end if
          PRINT'(A5,F11.2,3X,F8.3,F8.3,F8.3)', &
               & ' *** ', &
               & dum_yr, &
               & 100.0*(1.0/SUM(phys_ocn(ipo_A,:,:,n_k)))*SUM(phys_ocn(ipo_A,:,:,n_k)*phys_ocnatm(ipoa_seaice,:,:)), &
               & SUM((1.0 - phys_ocnatm(ipoa_seaice,:,:))*phys_ocn(ipo_A,:,:,n_k)*ocn(io_T,:,:,n_k))/loc_ocn_tot_A - const_zeroC, &
               & SUM((1.0 - phys_ocnatm(ipoa_seaice,:,:))*phys_ocn(ipo_A,:,:,n_k)*ocn(io_S,:,:,n_k))/loc_ocn_tot_A
          ! ###################################################################################################################### !
       end select
    end if

  END SUBROUTINE sub_echo_runtime
  ! ****************************************************************************************************************************** !


  ! ****************************************************************************************************************************** !
  ! RUN-TIME max,min VALUE REPORTING
  SUBROUTINE sub_echo_maxmin()
    ! local variables
    integer::i,j,k
    integer::l,io
    integer::loc_i_min,loc_j_min,loc_k_min
    integer::loc_i_max,loc_j_max,loc_k_max
    real::loc_value_min
    real::loc_value_max
    real::loc_value,loc_tot,loc_frac,loc_standard

    ! *** determine max and min ocean tracer values + location ***
    IF (ctrl_audit) THEN
       DO l=1,n_l_ocn
          io = conv_iselected_io(l)
          loc_value_min = const_real_nullhigh
          loc_value_max = const_real_null
          DO i=1,n_i
             DO j=1,n_j
                do k=goldstein_k1(i,j),n_k
                   SELECT CASE (ocn_type(io))
                   CASE (0,1)
                      loc_value = ocn(io,i,j,k)
                   case (n_itype_min:n_itype_max)
                      loc_tot = ocn(ocn_dep(io),i,j,k)
                      loc_frac = ocn(io,i,j,k)
                      loc_standard = const_standards(ocn_type(io))
                      loc_value = fun_calc_isotope_delta(loc_tot,loc_frac,loc_standard,.FALSE.,const_nulliso)
                   case default
                      loc_value = 0.0
                   END SELECT
                   if (loc_value < loc_value_min) then
                      loc_value_min = loc_value
                      loc_i_min = i
                      loc_j_min = j
                      loc_k_min = k
                   end if
                   if (loc_value > loc_value_max) then
                      loc_value_max = loc_value
                      loc_i_max = i
                      loc_j_max = j
                      loc_k_max = k
                   end if
                end do
             end do
          end DO
          PRINT'(A5,A16,A3,A6,E12.4,A2,I2,A1,I2,A1,I2,A4,A6,E12.4,A2,I2,A1,I2,A1,I2,A1)', &
               & '     ', &
               & string_ocn(io), &
               & ' / ', &
               & 'min = ', &
               & loc_value_min, &
               & ' (', &
               & loc_i_min, &
               & ',', &
               & loc_j_min, &
               & ',', &
               & loc_k_min, &
               & ') / ', &
               & 'max = ', &
               & loc_value_max, &
               & ' (', &
               & loc_i_max, &
               & ',', &
               & loc_j_max, &
               & ',', &
               & loc_k_max, &
               & ')'
       end do
    end if

  END SUBROUTINE sub_echo_maxmin
  ! ****************************************************************************************************************************** !


  ! ****************************************************************************************************************************** !
  ! Copy of GOLDSTEIn overturning streamfunction calculation
  SUBROUTINE sub_calc_psi(dum_u,dum_opsi,dum_opsia,dum_opsip,dum_zpsi,dum_opsia_minmax,dum_opsip_minmax)
    ! dummy arguments
    REAL,INTENT(in),DIMENSION(3,n_i,n_j,n_k)::dum_u
    REAL,INTENT(out),DIMENSION(0:n_j,0:n_k)::dum_opsi,dum_opsia,dum_opsip,dum_zpsi
    REAL,INTENT(out),DIMENSION(2)::dum_opsia_minmax,dum_opsip_minmax
    ! local variables
    INTEGER::i,j,k
    REAL::loc_ominp,loc_omaxp
    REAL::loc_omina,loc_omaxa
    REAL,DIMENSION(n_j,n_k)::loc_ou,loc_zu
    REAL,DIMENSION(0:n_j,0:n_k)::loc_opsi,loc_opsia,loc_opsip,loc_zpsi
    ! initialize arrays
    loc_ou(:,:)    = 0.0
    loc_zu(:,:)    = 0.0
    loc_opsi(:,:)  = 0.0
    loc_opsia(:,:) = 0.0
    loc_opsip(:,:) = 0.0
    loc_zpsi(:,:)  = 0.0
    ! Calculate global meridional overturning streamfunction opsi (on C grid only)
    DO j=1,n_j-1
       DO k=1,n_k-1
          loc_ou(j,k) = 0.0
          DO i=1,n_i
             loc_ou(j,k) = loc_ou(j,k) + goldstein_cv(j)*dum_u(2,i,j,k)*goldstein_dphi
          END DO
          loc_opsi(j,k) = loc_opsi(j,k-1) - goldstein_dz(k)*loc_ou(j,k)
       END DO
    END DO
    if (goldstein_jsf < n_j) then
!!$    select case (fname_topo)
!!$    case ('worbe2', 'worjh2', 'worjh4', 'worlg4', 'p_worbe2', 'p_worjh2', 'GIteiiaa', 'GIteiiva')
       ! Pacific overturning streamfunction
       loc_ominp = 0.0
       loc_omaxp = 0.0
       DO j=goldstein_jsf+1,n_j-1
          DO k=1,n_k-1
             loc_ou(j,k) = 0.0
             DO i=goldstein_ips(j),goldstein_ipf(j)
                loc_ou(j,k) = loc_ou(j,k) + goldstein_cv(j)*dum_u(2,i,j,k)*goldstein_dphi
             ENDDO
             loc_opsip(j,k) = loc_opsip(j,k-1) - goldstein_dz(k)*loc_ou(j,k)
             IF(loc_opsip(j,k) < loc_ominp) loc_ominp = loc_opsip(j,k)
             IF(loc_opsip(j,k) > loc_omaxp) loc_omaxp = loc_opsip(j,k)
          ENDDO
       ENDDO
       dum_opsip_minmax(1) = loc_ominp
       dum_opsip_minmax(2) = loc_omaxp
       ! Atlantic overturning streamfunction
       ! NOTE: Atlantic calculation hacked so that only the deeper 1/2 of the maximum is calculated
       loc_omina = 0.0
       loc_omaxa = 0.0
       DO j=goldstein_jsf+1,n_j-1
          DO k=1,n_k-1
             loc_ou(j,k) = 0.0
             DO i=goldstein_ias(j),goldstein_iaf(j)
                loc_ou(j,k) = loc_ou(j,k) + goldstein_cv(j)*dum_u(2,i,j,k)*goldstein_dphi
             ENDDO
             loc_opsia(j,k) = loc_opsia(j,k-1) - goldstein_dz(k)*loc_ou(j,k)
             IF((loc_opsia(j,k) < loc_omina) .AND. (k <= int(real(n_k)/2.0))) loc_omina = loc_opsia(j,k)
             IF((loc_opsia(j,k) > loc_omaxa) .AND. (k <= int(real(n_k)/2.0))) loc_omaxa = loc_opsia(j,k)
          ENDDO
       ENDDO
       dum_opsia_minmax(1) = loc_omina
       dum_opsia_minmax(2) = loc_omaxa
    else
       dum_opsip_minmax(:) = -999
       dum_opsia_minmax(:) = -999
    end if
!!$    case default
!!$       dum_opsip_minmax(:) = -999
!!$       dum_opsia_minmax(:) = -999
!!$    end select
    ! PSI
    loc_zpsi(:,:) = 0.0
    DO i=1,n_i-1
       DO k=1,n_k-1
          loc_zu(i,k) = 0
          DO j=1,n_j
             loc_zu(i,k) = loc_zu(i,k) + dum_u(1,i,j,k)/goldstein_c(j)*goldstein_ds
          ENDDO
          loc_zpsi(i,k) = loc_zpsi(i,k-1) - goldstein_dz(k)*loc_zu(i,k)
       ENDDO
    ENDDO
    ! initalize results arrays
    ! NOTE: otherwise you risk passing a NaN at index 0 ... !!! (it has happened!)
    dum_opsi(:,:)  = 0.0
    dum_opsia(:,:) = 0.0
    dum_opsip(:,:) = 0.0
    dum_zpsi(:,:)  = 0.0
    ! set results arrays
    dum_opsi(1:n_j,1:n_k)  = loc_opsi(1:n_j,1:n_k)
    dum_opsia(1:n_j,1:n_k) = loc_opsia(1:n_j,1:n_k)
    dum_opsip(1:n_j,1:n_k) = loc_opsip(1:n_j,1:n_k)
    dum_zpsi(1:n_j,1:n_k)  = loc_zpsi(1:n_j,1:n_k)
  END SUBROUTINE sub_calc_psi
  ! ****************************************************************************************************************************** !


END MODULE biogem_data_ascii
