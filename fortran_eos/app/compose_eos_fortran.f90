program compose_eos_fortran
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use compose_eos_types
  use compose_eos_component, only: extract_core_rows, extract_crust_rows, verify_core_roundtrip
  use compose_eos_rmf, only: ddrmf_diagnostic_t, evaluate_ddrmf
  use compose_eos_cld, only: cld_reconstruct_model
  use compose_eos_tov, only: tov_love_result_t, solve_tov_love_smooth, solve_tov_love_maxwell, solve_tov_love_layered, solve_tov_layered_target
  use compose_eos_io
  use compose_eos_verify
  use compose_eos_reconstruct, only: fill_density_gap, reconstruct_master
  use compose_eos_causality, only: causal_complete, causal_completion_report_t
  use compose_eos_matching, only: match_crust_core, match_report_t
  use compose_eos_phase_transition, only: construct_maxwell_transition, maxwell_transition_report_t, &
                                         diagnose_maxwell_phase, maxwell_status_category
  use compose_eos_wigner_seitz, only: wigner_seitz_state_t, reconstruct_wigner_seitz_table, &
                                       wigner_seitz_output_hash, reconstruct_compo_closure_ws
  implicit none
  type(eos_data_t)::eos,out,crust,core,phase_low,phase_high,readback
  type(verify_report_t)::report
  type(causal_completion_report_t)::causal_report
  type(match_report_t)::match_report
  type(maxwell_transition_report_t)::phase_report
  type(ddrmf_diagnostic_t)::rmf_diagnostic
  type(tov_love_result_t)::tov_result
  type(wigner_seitz_state_t), allocatable :: ws_states(:)
  character(len=32)::action
  character(len=2048)::arg1,arg2,arg3
  character(len=128)::arg4,arg5,arg6,arg7,window_arg
  logical :: strict_cells,bounded_match
  real(wp) :: density_window(2)
  integer :: bound_index
  character(len=512)::status
  character(len=512)::phase_diagnostic_global_status
  character(len=40)::phase_diagnostic_global_category
  integer::narg,ios,n_fill,fit_points,gap_phase,n_points,n_bridge
  integer::core_first,core_last,expected_source_n,expected_phase
  integer::crust_outer_last,expected_outer_phase,expected_inner_phase
  integer::tov_n_high,tov_n_low,tov_mode,tov_n_pc,i_pc
  integer::ws_n_valid,ws_reconstructed_rows,ws_receipt_u,ws_receipt_ios
  real(wp)::ws_max_baryon_res,ws_max_charge_res
  character(len=16)::ws_hash_hex
  character(len=16)::ws_beta_str
  real(wp)::cs2_extension,n_max_requested,smooth_sigma,dissolution_tol
  real(wp)::min_ratio_local,best_sel
  real(wp)::cld_sigma_0,cld_b,cld_rho_min,cld_rho_max
  real(wp),allocatable::tov_p_high(:),tov_e_high(:),tov_p_low(:),tov_e_low(:),tov_pc_list(:)
  real(wp)::layer_dlogp,first_failure_bounds(2)
  logical::has_layer_audit
  real(wp)::tov_pc,tov_ptrans,tov_deps,tov_p,tov_e
  integer::cld_n_points
  integer::igap_sel
  integer::phase_diagnostic_valid_intervals
  logical::has_gap_phase,drop_composition,local_neutrality_confirmed
  logical::smooth_master_flag,fix_dissolution,recompute_extra_cs2,outer_crust_corrected
  logical::has_min_ratio
  character(len=256)::why
  action='';arg1='';arg2='';arg3='';arg4='';arg5='';arg6='';arg7=''
  narg=command_argument_count()
  if(narg<2)then
    write(*,'(a)')'usage: compose_eos_fortran {rmf-evaluate|read|verify|verify-csv|normalize|write|extract-core|extract-crust|fill-gap|reconstruct-master|causal-complete|match-core|maxwell-transition|cld-reconstruct|tov-love|wigner-seitz|reconstruct-compo-native} INPUT OUTPUT [OPTIONS]'
    stop 2
  endif
  call get_command_argument(1,action,status=ios)
  call get_command_argument(2,arg1,status=ios)
  if(narg>=3)call get_command_argument(3,arg2,status=ios)
  if(narg>=4)call get_command_argument(4,arg3,status=ios)
  if(narg>=5)call get_command_argument(5,arg4,status=ios)
  if(narg>=6)call get_command_argument(6,arg5,status=ios)
  if(narg>=7)call get_command_argument(7,arg6,status=ios)
  if(narg>=8)call get_command_argument(8,arg7,status=ios)
  select case(trim(action))
  case('rmf-evaluate')
    if(narg/=3)then
      call emit_failure('rmf-evaluate requires model_id and baryon_density_fm^-3');stop 2
    endif
    read(arg2,*,iostat=ios)n_max_requested
    if(ios/=0)then;call emit_failure('invalid baryon density for rmf-evaluate');stop 2;endif
    call evaluate_ddrmf(trim(arg1),n_max_requested,rmf_diagnostic,status)
    if(status/='ok')then;call emit_failure(trim(status));stop 3;endif
    if(rmf_diagnostic%beta%muon_active)then
      write(*,'(a)')'{"status":"ok","operation":"rmf-evaluate","model":"'//trim(arg1)// &
        '","rho_b_fm3":'//trim(real_text(n_max_requested))// &
        ',"yp":'//trim(real_text(rmf_diagnostic%beta%yp))// &
        ',"ye":'//trim(real_text(rmf_diagnostic%beta%ye))// &
        ',"ymu":'//trim(real_text(rmf_diagnostic%beta%ymu))// &
        ',"rho_e_fm3":'//trim(real_text(rmf_diagnostic%beta%rho_e))// &
        ',"rho_mu_fm3":'//trim(real_text(rmf_diagnostic%beta%rho_mu))// &
        ',"mu_e_mev":'//trim(real_text(rmf_diagnostic%beta%mu_e))// &
        ',"mu_mu_mev":'//trim(real_text(rmf_diagnostic%beta%mu_mu))// &
        ',"muon_branch":"ACTIVE","muon_onset_rho_p_fm3":'//trim(real_text(rmf_diagnostic%beta%muon_onset_rho_p))// &
        ',"muon_onset_gap_mev":0.0'// &
        ',"mu_n_mev":'//trim(real_text(rmf_diagnostic%beta%baryons%mu_n))// &
        ',"mu_p_mev":'//trim(real_text(rmf_diagnostic%beta%baryons%mu_p))// &
        ',"eps_total_mev_fm3":'//trim(real_text(rmf_diagnostic%beta%eps_total))// &
        ',"pressure_total_mev_fm3":'//trim(real_text(rmf_diagnostic%beta%p_total))// &
        ',"beta_residual_mev":'//trim(real_text(rmf_diagnostic%beta%beta_residual))// &
        ',"charge_residual_fm3":'//trim(real_text(rmf_diagnostic%beta%charge_residual))// &
        ',"pressure_identity_residual_mev_fm3":'//trim(real_text(rmf_diagnostic%beta%baryons%pressure_identity_residual))// &
        ',"scalar_field_residual_mev":'//trim(real_text(rmf_diagnostic%beta%baryons%scalar_field_residual))// &
        ',"sigma_rearrangement_mev":'//trim(real_text(rmf_diagnostic%beta%baryons%sigma_r))// &
        ',"symmetry_step":'//trim(real_text(rmf_diagnostic%symmetry_step))// &
        ',"symmetry_second_derivative_mev":'//trim(real_text(rmf_diagnostic%symmetry_second_derivative))// &
        ',"symmetry_pnm_minus_snm_mev":'//trim(real_text(rmf_diagnostic%symmetry_pnm_minus_snm))//'}'
    else
      write(*,'(a)')'{"status":"ok","operation":"rmf-evaluate","model":"'//trim(arg1)// &
        '","rho_b_fm3":'//trim(real_text(n_max_requested))// &
        ',"yp":'//trim(real_text(rmf_diagnostic%beta%yp))// &
        ',"ye":'//trim(real_text(rmf_diagnostic%beta%ye))// &
        ',"ymu":'//trim(real_text(rmf_diagnostic%beta%ymu))// &
        ',"rho_e_fm3":'//trim(real_text(rmf_diagnostic%beta%rho_e))// &
        ',"rho_mu_fm3":'//trim(real_text(rmf_diagnostic%beta%rho_mu))// &
        ',"mu_e_mev":'//trim(real_text(rmf_diagnostic%beta%mu_e))// &
        ',"mu_mu_mev":null,"muon_branch":"INACTIVE_BELOW_THRESHOLD"'// &
        ',"muon_onset_rho_p_fm3":'//trim(real_text(rmf_diagnostic%beta%muon_onset_rho_p))// &
        ',"muon_onset_gap_mev":'//trim(real_text(rmf_diagnostic%beta%muon_onset_gap))// &
        ',"mu_n_mev":'//trim(real_text(rmf_diagnostic%beta%baryons%mu_n))// &
        ',"mu_p_mev":'//trim(real_text(rmf_diagnostic%beta%baryons%mu_p))// &
        ',"eps_total_mev_fm3":'//trim(real_text(rmf_diagnostic%beta%eps_total))// &
        ',"pressure_total_mev_fm3":'//trim(real_text(rmf_diagnostic%beta%p_total))// &
        ',"beta_residual_mev":'//trim(real_text(rmf_diagnostic%beta%beta_residual))// &
        ',"charge_residual_fm3":'//trim(real_text(rmf_diagnostic%beta%charge_residual))// &
        ',"pressure_identity_residual_mev_fm3":'//trim(real_text(rmf_diagnostic%beta%baryons%pressure_identity_residual))// &
        ',"scalar_field_residual_mev":'//trim(real_text(rmf_diagnostic%beta%baryons%scalar_field_residual))// &
        ',"sigma_rearrangement_mev":'//trim(real_text(rmf_diagnostic%beta%baryons%sigma_r))// &
        ',"symmetry_step":'//trim(real_text(rmf_diagnostic%symmetry_step))// &
        ',"symmetry_second_derivative_mev":'//trim(real_text(rmf_diagnostic%symmetry_second_derivative))// &
        ',"symmetry_pnm_minus_snm_mev":'//trim(real_text(rmf_diagnostic%symmetry_pnm_minus_snm))//'}'
    endif
  case('read','read-internal')
    if(narg/=3)then;call emit_failure('read requires input CompOSE directory and output directory');stop 2;endif
    call read_compose(trim(arg1),eos,status)
    if(status/='ok')then;call emit_failure(trim(status));stop 3;endif
    call write_internal_csv(trim(arg2)//'/eos_data.csv',eos,status)
    if(status/='ok')then;call emit_failure(trim(status));stop 3;endif
    call write_metadata(trim(arg2)//'/eos_data.nml',eos,status)
    if(status/='ok')then;call emit_failure(trim(status));stop 3;endif
    if(trim(action)=='read')then
      call write_normalized_csv(trim(arg2)//'/normalized_eos.csv',eos,status)
      if(status/='ok')then;call emit_failure(trim(status));stop 3;endif
    endif
    write(*,'(a)')'{"status":"ok","operation":"read","n":'//integer_text(eos%n)//'}'
  case('verify')
    if(narg/=3)then;call emit_failure('verify requires CompOSE directory and JSON output path');stop 2;endif
    call read_compose(trim(arg1),eos,status)
    if(status/='ok')then;call emit_failure(trim(status));stop 3;endif
    call check_consistency(eos,report)
    call write_verify_json(trim(arg2),eos,report)
    if(report%overall)then
      write(*,'(a)')'{"status":"ok","operation":"verify","overall":"PASS"}'
    else
      write(*,'(a)')'{"status":"ok","operation":"verify","overall":"FAIL","failed_checks":"'//trim(report%failed_checks)//'"}'
    endif
  case('verify-csv')
    if(narg/=3)then;call emit_failure('verify-csv requires internal EOS directory and JSON output');stop 2;endif
    call read_internal_csv(trim(arg1)//'/eos_data.csv',trim(arg1)//'/eos_data.nml',eos,status)
    if(status/='ok')then;call emit_failure(trim(status));stop 3;endif
    call check_consistency(eos,report)
    call write_verify_json(trim(arg2),eos,report)
    if(report%overall)then
      write(*,'(a)')'{"status":"ok","operation":"verify-csv","overall":"PASS"}'
    else
      write(*,'(a)')'{"status":"ok","operation":"verify-csv","overall":"FAIL","failed_checks":"'//trim(report%failed_checks)//'"}'
    endif
  case('normalize')
    if(narg/=3)then;call emit_failure('normalize requires CompOSE directory and normalized CSV path');stop 2;endif
    call read_compose(trim(arg1),eos,status)
    if(status/='ok')then;call emit_failure(trim(status));stop 3;endif
    call write_normalized_csv(trim(arg2),eos,status)
    if(status/='ok')then;call emit_failure(trim(status));stop 3;endif
    write(*,'(a)')'{"status":"ok","operation":"normalize","n":'//integer_text(eos%n)//'}'
  case('write')
    if(narg/=3)then;call emit_failure('write requires internal EOS directory and output CompOSE directory');stop 2;endif
    call read_internal_csv(trim(arg1)//'/eos_data.csv',trim(arg1)//'/eos_data.nml',eos,status)
    if(status/='ok')then;call emit_failure(trim(status));stop 3;endif
    call write_compose(trim(arg2),eos,status)
    if(status/='ok')then;call emit_failure(trim(status));stop 3;endif
    write(*,'(a)')'{"status":"ok","operation":"write","n":'//integer_text(eos%n)//'}'
  case('fill-gap')
    if(narg<5.or.narg>7)then
      call emit_failure('fill-gap requires input internal EOS directory, output directory, n_fill, fit_points, and optional gap_phase and min_ratio');stop 2
    endif
    read(arg3,*,iostat=ios)n_fill
    if(ios/=0)then;call emit_failure('invalid n_fill');stop 2;endif
    read(arg4,*,iostat=ios)fit_points
    if(ios/=0)then;call emit_failure('invalid fit_points');stop 2;endif
    has_gap_phase=.false.;gap_phase=0
    min_ratio_local=5._wp
    has_min_ratio=.false.
    ! remaining args: gap_phase, then min_ratio (or just min_ratio)
    if(narg>=6)then
      ! arg5 could be gap_phase (int) or min_ratio (real); disambiguate by presence of a '.'
      if(index(arg5,'.')>0.or.index(arg5,'e')>0.or.index(arg5,'E')>0)then
        read(arg5,*,iostat=ios)min_ratio_local
        if(ios/=0)then;call emit_failure('invalid min_ratio');stop 2;endif
        has_min_ratio=.true.
        if(narg==7)then;call emit_failure('fill-gap: gap_phase and min_ratio both given but gap_phase must come first');stop 2;endif
      else
        has_gap_phase=.true.
        read(arg5,*,iostat=ios)gap_phase
        if(ios/=0)then;call emit_failure('invalid gap_phase');stop 2;endif
        if(narg==7)then
          read(arg6,*,iostat=ios)min_ratio_local
          if(ios/=0)then;call emit_failure('invalid min_ratio');stop 2;endif
          has_min_ratio=.true.
        endif
      endif
    endif
    call read_internal_csv(trim(arg1)//'/eos_data.csv',trim(arg1)//'/eos_data.nml',eos,status)
    if(status/='ok')then;call emit_failure(trim(status));stop 3;endif
    if(has_min_ratio)then
      call fill_density_gap(eos,n_fill,fit_points,gap_phase,has_gap_phase,out,status,min_ratio_local,igap_sel,best_sel)
    else
      call fill_density_gap(eos,n_fill,fit_points,gap_phase,has_gap_phase,out,status,igap_out=igap_sel,best_out=best_sel)
    endif
    if(status/='ok')then;call emit_failure(trim(status));stop 3;endif
    call write_internal_csv(trim(arg2)//'/eos_data.csv',out,status)
    if(status/='ok')then;call emit_failure(trim(status));stop 3;endif
    call write_metadata(trim(arg2)//'/eos_data.nml',out,status)
    if(status/='ok')then;call emit_failure(trim(status));stop 3;endif
    write(why,'(a,i0,a,i0,a,g0.6,a)')'{"status":"ok","operation":"fill-gap","n":',out%n,&
      ',"igap":',igap_sel,',"best_ratio":',best_sel,'}'
    write(*,'(a)')trim(why)
  case('causal-complete')
    if(narg/=6)then
      call emit_failure('causal-complete requires input internal directory, output directory, cs2_extension, n_max (zero selects source maximum), and n_points');stop 2
    endif
    read(arg3,*,iostat=ios)cs2_extension
    if(ios/=0)then;call emit_failure('invalid cs2_extension');stop 2;endif
    read(arg4,*,iostat=ios)n_max_requested
    if(ios/=0)then;call emit_failure('invalid n_max');stop 2;endif
    read(arg5,*,iostat=ios)n_points
    if(ios/=0)then;call emit_failure('invalid n_points');stop 2;endif
    call read_internal_csv(trim(arg1)//'/eos_data.csv',trim(arg1)//'/eos_data.nml',eos,status)
    if(status/='ok')then;call emit_failure(trim(status));stop 3;endif
    call causal_complete(eos,cs2_extension,n_max_requested,n_points,out,causal_report,status)
    if(status/='ok')then;call emit_failure(trim(status));stop 3;endif
    call write_internal_csv(trim(arg2)//'/eos_data.csv',out,status)
    if(status/='ok')then;call emit_failure(trim(status));stop 3;endif
    call write_metadata(trim(arg2)//'/eos_data.nml',out,status)
    if(status/='ok')then;call emit_failure(trim(status));stop 3;endif
    write(*,'(a)')'{"status":"ok","operation":"causal-complete","n":'//integer_text(out%n)// &
      ',"crossing_left_index":'//integer_text(causal_report%crossing_left_index)// &
      ',"n_match":'//real_text(causal_report%n_match)// &
      ',"pressure_match":'//real_text(causal_report%pressure_match)// &
      ',"energy_match":'//real_text(causal_report%energy_match)// &
      ',"mu_match":'//real_text(causal_report%mu_match)// &
      ',"source_mu_match":'//real_text(causal_report%source_mu_match)// &
      ',"mu_match_relative_residual":'//real_text(causal_report%mu_match_relative_residual)// &
      ',"source_max_cs2":'//real_text(causal_report%source_max_cs2)// &
      ',"cs2_extension":'//real_text(causal_report%cs2_extension)// &
      ',"n_max":'//real_text(causal_report%n_max)// &
      ',"n_tail_points":'//integer_text(causal_report%n_tail_points)// &
      ',"composition_omitted":'//logical_text(causal_report%composition_omitted)// &
      ',"sound_speed_continuous":'//logical_text(causal_report%sound_speed_continuous)//'}'
  case('match-core')
    bounded_match=narg==10.or.narg==11
    strict_cells=narg==8.or.narg==11
    if(.not.bounded_match.and.narg/=7.and.narg/=8)then
      call emit_failure('match-core requires CRUST_INTERNAL CORE_INTERNAL OUTPUT METHOD N_BRIDGE DROP_COMPOSITION [--density-window LO HI] [--require-causal-cells]');stop 2
    endif
    if(bounded_match)then
      if(trim(arg7)/='--density-window')then
        call emit_failure('expected --density-window LO HI');stop 2
      endif
      do bound_index=1,2
        call get_command_argument(8+bound_index,window_arg,status=ios)
        if(ios/=0.or.len_trim(window_arg)==0.or.verify(trim(window_arg),'0123456789eEdD.+-')/=0)then
          call emit_failure('invalid --density-window value');stop 2
        endif
        read(window_arg,*,iostat=ios)density_window(bound_index)
        if(ios/=0)then;call emit_failure('invalid --density-window value');stop 2;endif
      enddo
      if(.not.all(ieee_is_finite(density_window)))then
        call emit_failure('nonfinite --density-window value');stop 2
      endif
      if(density_window(1)<=0._wp.or.density_window(1)>=density_window(2))then
        call emit_failure('--density-window requires 0 < LO < HI in fm^-3');stop 2
      endif
    endif
    if(strict_cells)then
      call get_command_argument(narg,window_arg,status=ios)
      if(ios/=0.or.trim(window_arg)/='--require-causal-cells')then
        call emit_failure('expected [--density-window LO HI] [--require-causal-cells]');stop 2
      endif
    endif
    read(arg5,*,iostat=ios)n_bridge
    if(ios/=0)then;call emit_failure('invalid n_bridge');stop 2;endif
    select case(trim(adjustl(arg6)))
    case('true','TRUE','.true.','1')
      drop_composition=.true.
    case('false','FALSE','.false.','0')
      drop_composition=.false.
    case default
      call emit_failure('DROP_COMPOSITION must be true or false');stop 2
    end select
    call read_internal_csv(trim(arg1)//'/eos_data.csv',trim(arg1)//'/eos_data.nml',crust,status)
    if(status/='ok')then;call emit_failure('invalid crust input: '//trim(status));stop 3;endif
    call read_internal_csv(trim(arg2)//'/eos_data.csv',trim(arg2)//'/eos_data.nml',core,status)
    if(status/='ok')then;call emit_failure('invalid core input: '//trim(status));stop 3;endif
    if(bounded_match)then
      call match_crust_core(crust,core,trim(arg4),n_bridge,drop_composition,out,match_report,status,density_window)
    else
      call match_crust_core(crust,core,trim(arg4),n_bridge,drop_composition,out,match_report,status)
    endif
    if(status/='ok')then;call emit_match_failure(trim(status));stop 3;endif
    if(strict_cells.and.any(match_report%cell_counts(:,2:3)/=0))then
      call emit_match_failure('causal cell audit contains violating or unresolved cells');stop 3
    endif
    call write_internal_csv(trim(arg3)//'/eos_data.csv',out,status)
    if(status/='ok')then;call emit_failure(trim(status));stop 3;endif
    call write_metadata(trim(arg3)//'/eos_data.nml',out,status)
    if(status/='ok')then;call emit_failure(trim(status));stop 3;endif
    write(*,'(a)')'{"status":"ok","operation":"match-core","n":'//integer_text(out%n)// &
      ',"method":"'//trim(match_report%method)//'","construction_kind":"'//trim(match_report%construction_kind)// &
      '","spline_mode":"'//trim(match_report%spline_mode)//'","i1":'//integer_text(match_report%i1)// &
      ',"i2":'//integer_text(match_report%i2)//',"n_bridge":'//integer_text(match_report%n_bridge)// &
      ',"n1":'//real_text(match_report%n1)//',"n2":'//real_text(match_report%n2)// &
      ',"P1":'//real_text(match_report%p1)//',"P2":'//real_text(match_report%p2)// &
      ',"F1":'//real_text(match_report%f1)//',"F2":'//real_text(match_report%f2)// &
      ',"mu1":'//real_text(match_report%mu1)//',"mu2":'//real_text(match_report%mu2)// &
      ',"cs2_source_left":'//real_text(match_report%cs2_source_left)// &
      ',"cs2_source_right":'//real_text(match_report%cs2_source_right)// &
      ',"cs2_left":'//real_text(match_report%cs2_left)//',"cs2_right":'//real_text(match_report%cs2_right)// &
      ',"cs2_min":'//real_text(match_report%cs2_min)//',"cs2_max":'//real_text(match_report%cs2_max)// &
      ',"css_single_sound_speed":'//real_text(match_report%css_single_sound_speed)// &
      ',"css_transition_nb_low":'//real_text(match_report%css_transition_nb_low)// &
      ',"css_transition_nb_high":'//real_text(match_report%css_transition_nb_high)// &
      ',"css_transition_delta_nb":'//real_text(match_report%css_transition_delta_nb)// &
      ',"css_transition_delta_eps":'//real_text(match_report%css_transition_delta_eps)// &
      ',"css_transition_epsilon_low":'//real_text(match_report%css_transition_epsilon_low)// &
      ',"css_transition_epsilon_high":'//real_text(match_report%css_transition_epsilon_high)// &
      ',"css_transition_pressure":'//real_text(match_report%css_transition_pressure)// &
      ',"css_transition_mu":'//real_text(match_report%css_transition_mu)// &
      ',"css_transition_low_index":'//integer_text(match_report%css_transition_low_index)// &
      ',"css_transition_high_index":'//integer_text(match_report%css_transition_high_index)// &
      ',"css_core_bridge_index":'//integer_text(match_report%css_core_bridge_index)// &
      ',"bridge_phase_id":'//integer_text(match_report%bridge_phase_id)// &
      ',"output_phase_ids":'//integer_array_text(out%iphase)// &
      ',"seidov_critical_delta_eps":'//real_text(match_report%seidov_critical_delta_eps)// &
      ',"seidov_ratio":'//real_text(match_report%seidov_ratio)// &
      ',"seidov_small_core_stable":'//logical_text(match_report%seidov_small_core_stable)// &
      ',"pressure_span":'//real_text(match_report%pressure_span)// &
      ',"first_law_relative_residual":'//real_text(match_report%first_law_relative_residual)// &
      ',"dm_mass_gauge_meV":'//real_text(match_report%dm_mass_gauge_meV)// &
      ',"source_euler_residual_meV":'//real_text(match_report%source_euler_residual_meV)// &
      ',"source_euler_relative_residual":'//real_text(match_report%source_euler_relative_residual)// &
      ',"composition_dropped":'//logical_text(match_report%composition_dropped)// &
      ',"is_exact_maxwell":'//logical_text(match_report%is_exact_maxwell)// &
      ',"seidov_applicable":'//logical_text(match_report%seidov_applicable)//match_search_json()//'}'
  case('reconstruct-master')
    if(narg/=8)then
      call emit_failure('reconstruct-master requires INPUT_INTERNAL OUTPUT_INTERNAL SMOOTH SMOOTH_SIGMA FIX_DISSOLUTION DISSOLUTION_TOL RECOMPUTE_EXTRA_CS2');stop 2
    endif
    select case(trim(adjustl(arg3)))
    case('true','TRUE','.true.','1')
      smooth_master_flag=.true.
    case('false','FALSE','.false.','0')
      smooth_master_flag=.false.
    case default
      call emit_failure('SMOOTH must be true or false');stop 2
    end select
    read(arg4,*,iostat=ios)smooth_sigma
    if(ios/=0)then;call emit_failure('invalid SMOOTH_SIGMA');stop 2;endif
    select case(trim(adjustl(arg5)))
    case('true','TRUE','.true.','1')
      fix_dissolution=.true.
    case('false','FALSE','.false.','0')
      fix_dissolution=.false.
    case default
      call emit_failure('FIX_DISSOLUTION must be true or false');stop 2
    end select
    read(arg6,*,iostat=ios)dissolution_tol
    if(ios/=0)then;call emit_failure('invalid DISSOLUTION_TOL');stop 2;endif
    select case(trim(adjustl(arg7)))
    case('true','TRUE','.true.','1')
      recompute_extra_cs2=.true.
    case('false','FALSE','.false.','0')
      recompute_extra_cs2=.false.
    case default
      call emit_failure('RECOMPUTE_EXTRA_CS2 must be true or false');stop 2
    end select
    call read_internal_csv(trim(arg1)//'/eos_data.csv',trim(arg1)//'/eos_data.nml',eos,status)
    if(status/='ok')then;call emit_failure('invalid EOS input: '//trim(status));stop 3;endif
    call reconstruct_master(eos,smooth_master_flag,smooth_sigma,fix_dissolution, &
      dissolution_tol,recompute_extra_cs2,out,outer_crust_corrected,status)
    if(status/='ok')then;call emit_failure(trim(status));stop 3;endif
    call write_internal_csv(trim(arg2)//'/eos_data.csv',out,status)
    if(status/='ok')then;call emit_failure(trim(status));stop 3;endif
    call write_metadata(trim(arg2)//'/eos_data.nml',out,status)
    if(status/='ok')then;call emit_failure(trim(status));stop 3;endif
    write(*,'(a)')'{"status":"ok","operation":"reconstruct-master","n":'//integer_text(out%n)// &
      ',"composition_reconstructed":'//logical_text(out%composition_available)// &
      ',"outer_crust_correction_applied":'//logical_text(outer_crust_corrected)// &
      ',"q_extra_recomputed_as_cs2":'//logical_text(recompute_extra_cs2)//'}'
  case('maxwell-phase-diagnostic')
    if(narg/=3)then
      call emit_failure('maxwell-phase-diagnostic requires PHASE_INTERNAL OUTPUT_CSV');stop 2
    endif
    call read_internal_csv(trim(arg1)//'/eos_data.csv',trim(arg1)//'/eos_data.nml',eos,status)
    if(status/='ok')then;call emit_failure(trim(status));stop 3;endif
    call diagnose_maxwell_phase(eos,trim(arg2),phase_diagnostic_valid_intervals,phase_diagnostic_global_status,status)
    if(status/='ok')then;call emit_failure(trim(status));stop 3;endif
    phase_diagnostic_global_category=maxwell_status_category(phase_diagnostic_global_status)
    if(phase_diagnostic_global_status=='ok')phase_diagnostic_global_category='PASS'
    write(*,'(a)')'{"status":"ok","operation":"maxwell-phase-diagnostic","source_rows":'//integer_text(eos%n)// &
      ',"interval_count":'//integer_text(eos%n-1)// &
      ',"valid_intervals":'//integer_text(phase_diagnostic_valid_intervals)// &
      ',"source_beta_equilibrated":'//logical_text(eos%beta_equilibrated)// &
      ',"interval_beta_summary":"recomputed_from_selected_Q5"'// &
      ',"global_validation_category":"'//trim(phase_diagnostic_global_category)// &
      '","global_validation_message":"'//trim(phase_diagnostic_global_status)//'"}'
  case('maxwell-transition')
    if(narg/=5)then
      call emit_failure('maxwell-transition requires LOW_PHASE_INTERNAL HIGH_PHASE_INTERNAL OUTPUT_INTERNAL LOCAL_NEUTRALITY_CONFIRMED');stop 2
    endif
    select case(trim(adjustl(arg4)))
    case('true','TRUE','.true.','1')
      local_neutrality_confirmed=.true.
    case('false','FALSE','.false.','0')
      local_neutrality_confirmed=.false.
    case default
      call emit_failure('LOCAL_NEUTRALITY_CONFIRMED must be true or false');stop 2
    end select
    call read_internal_csv(trim(arg1)//'/eos_data.csv',trim(arg1)//'/eos_data.nml',phase_low,status)
    if(status/='ok')then;call emit_failure('invalid low-density phase: '//trim(status));stop 3;endif
    call read_internal_csv(trim(arg2)//'/eos_data.csv',trim(arg2)//'/eos_data.nml',phase_high,status)
    if(status/='ok')then;call emit_failure('invalid high-density phase: '//trim(status));stop 3;endif
    call construct_maxwell_transition(phase_low,phase_high,local_neutrality_confirmed,out,phase_report,status)
    if(status/='ok')then
      ! Emit a STRUCTURED failure JSON so the v2 Python layer can consume the
      ! stable category directly instead of inferring it from free-form text
      ! (§4 fix: replace text-based category inference with structured status).
      call emit_maxwell_failure(trim(status));stop 3
    endif
    call write_internal_csv(trim(arg3)//'/eos_data.csv',out,status)
    if(status/='ok')then;call emit_failure(trim(status));stop 3;endif
    call write_metadata(trim(arg3)//'/eos_data.nml',out,status)
    if(status/='ok')then;call emit_failure(trim(status));stop 3;endif
    write(*,'(a)')'{"status":"ok","operation":"maxwell-transition","n":'//integer_text(out%n)// &
      ',"mass_normalization_semantics":"physical_energy_preserving_Q_reencoding"'// &
      ',"physical_energy_shift_mev":0.0'// &
      ',"retained_thermodynamic_rows":"physical_columns_preserved_without_reconstruction"'// &
      ',"rest_energy_reference_mev":{"low":['//real_text(phase_low%mn)//','//real_text(phase_low%mp)// &
      '],"high":['//real_text(phase_high%mn)//','//real_text(phase_high%mp)// &
      '],"output":['//real_text(out%mn)//','//real_text(out%mp)//']}'// &
      ',"pressure_crossings":'//integer_text(phase_report%pressure_crossings)// &
      ',"low_phase_rows":'//integer_text(phase_report%low_phase_rows)// &
      ',"high_phase_rows":'//integer_text(phase_report%high_phase_rows)// &
      ',"mu_transition":'//real_text(phase_report%mu_transition)// &
      ',"pressure_transition":'//real_text(phase_report%pressure_transition)// &
      ',"n_low":'//real_text(phase_report%n_low)//',"n_high":'//real_text(phase_report%n_high)// &
      ',"epsilon_low":'//real_text(phase_report%epsilon_low)//',"epsilon_high":'//real_text(phase_report%epsilon_high)// &
      ',"density_jump":'//real_text(phase_report%density_jump)// &
      ',"latent_energy_density":'//real_text(phase_report%latent_energy_density)// &
      ',"maxwell_identity_residual":'//real_text(phase_report%maxwell_identity_residual)// &
      ',"interface_pressure_encoding_difference":'//real_text(phase_report%interface_pressure_encoding_difference)// &
      ',"interface_pressure_roundoff_bound":'//real_text(phase_report%interface_pressure_roundoff_bound)// &
      ',"max_euler_residual_low":'//real_text(phase_report%max_euler_residual_low)// &
      ',"max_euler_residual_high":'//real_text(phase_report%max_euler_residual_high)// &
      ',"min_cs2_low":'//real_text(phase_report%min_cs2_low)// &
      ',"max_cs2_low":'//real_text(phase_report%max_cs2_low)// &
      ',"min_cs2_high":'//real_text(phase_report%min_cs2_high)// &
      ',"max_cs2_high":'//real_text(phase_report%max_cs2_high)// &
      ',"min_cs2":'//real_text(min(phase_report%min_cs2_low,phase_report%min_cs2_high))// &
      ',"max_cs2":'//real_text(max(phase_report%max_cs2_low,phase_report%max_cs2_high))//'}'
  case('extract-core')
    if(narg/=7)then
      call emit_failure('extract-core requires SOURCE_COMPOSE OUTPUT_COMPOSE FIRST_ROW LAST_ROW EXPECTED_SOURCE_N EXPECTED_Iphase_OR_MINUS1');stop 2
    endif
    read(arg3,*,iostat=ios)core_first
    if(ios/=0)then;call emit_failure('invalid FIRST_ROW');stop 2;endif
    read(arg4,*,iostat=ios)core_last
    if(ios/=0)then;call emit_failure('invalid LAST_ROW');stop 2;endif
    read(arg5,*,iostat=ios)expected_source_n
    if(ios/=0)then;call emit_failure('invalid EXPECTED_SOURCE_N');stop 2;endif
    read(arg6,*,iostat=ios)expected_phase
    if(ios/=0)then;call emit_failure('invalid EXPECTED_Iphase');stop 2;endif
    call read_compose(trim(arg1),eos,status)
    if(status/='ok')then;call emit_failure('invalid source CompOSE table: '//trim(status));stop 3;endif
    call extract_core_rows(eos,core_first,core_last,expected_source_n,expected_phase,out,status)
    if(status/='ok')then;call emit_failure(trim(status));stop 3;endif
    call write_compose(trim(arg2),out,status)
    if(status/='ok')then;call emit_failure('native core-only CompOSE write failed: '//trim(status));stop 3;endif
    call read_compose(trim(arg2),readback,status)
    if(status/='ok')then;call emit_failure('native core-only CompOSE readback failed: '//trim(status));stop 3;endif
    call verify_core_roundtrip(out,readback,status)
    if(status/='ok')then;call emit_failure(trim(status));stop 4;endif
    write(*,'(a)')'{"status":"ok","operation":"extract-core","n":'//integer_text(out%n)// &
      ',"first_source_row":'//integer_text(core_first)//',"last_source_row":'//integer_text(core_last)// &
      ',"source_inb_start":'//integer_text(eos%inb_start)//',"output_inb_start":'//integer_text(out%inb_start)// &
      ',"expected_phase":'//integer_text(expected_phase)//',"native_readback":"PASS"}'
  case('extract-crust')
    if(narg/=7)then
      call emit_failure('extract-crust requires SOURCE_COMPOSE OUTPUT_COMPOSE EXPECTED_SOURCE_N OUTER_LAST EXPECTED_OUTER_Iphase EXPECTED_INNER_Iphase');stop 2
    endif
    read(arg3,*,iostat=ios)expected_source_n
    if(ios/=0)then;call emit_failure('invalid EXPECTED_SOURCE_N');stop 2;endif
    read(arg4,*,iostat=ios)crust_outer_last
    if(ios/=0)then;call emit_failure('invalid OUTER_LAST');stop 2;endif
    read(arg5,*,iostat=ios)expected_outer_phase
    if(ios/=0)then;call emit_failure('invalid EXPECTED_OUTER_Iphase');stop 2;endif
    read(arg6,*,iostat=ios)expected_inner_phase
    if(ios/=0)then;call emit_failure('invalid EXPECTED_INNER_Iphase');stop 2;endif
    call read_compose(trim(arg1),eos,status)
    if(status/='ok')then;call emit_failure('invalid source CompOSE table: '//trim(status));stop 3;endif
    call extract_crust_rows(eos,expected_source_n,crust_outer_last,expected_outer_phase, &
      expected_inner_phase,out,status)
    if(status/='ok')then;call emit_failure(trim(status));stop 3;endif
    call write_compose(trim(arg2),out,status,allow_source_physical_violations=.true.)
    if(status/='ok')then;call emit_failure('native source-preserving crust-only CompOSE write failed: '//trim(status));stop 3;endif
    call read_compose(trim(arg2),readback,status)
    if(status/='ok')then;call emit_failure('native crust-only CompOSE readback failed: '//trim(status));stop 3;endif
    call verify_core_roundtrip(out,readback,status)
    if(status/='ok')then;call emit_failure(trim(status));stop 4;endif
    write(*,'(a)')'{"status":"ok","operation":"extract-crust","n":'//integer_text(out%n)// &
      ',"outer_last_source_row":'//integer_text(crust_outer_last)// &
      ',"inner_first_source_row":'//integer_text(crust_outer_last+1)// &
      ',"outer_neutron_drip_nb":'//real_text(out%nb(crust_outer_last))// &
      ',"native_readback":"PASS"}'
  case('cld-reconstruct')
    ! Native CLD inner-crust reconstruction (E390-03 remaining subscope).
    !   arg1 = model_id (GPPVA_DD2/GPPVA_DDME2/GPPVA_TW)
    !   arg2 = sigma_0 (MeV/fm^2 surface tension scale, default 1.0)
    !   arg3 = b       (Lattimer exponent, default 1.0)
    !   arg4 = rho_min  (fm^-3, default 0.001)
    !   arg5 = rho_max  (fm^-3, default 0.08)
    !   arg6 = n_points (default 20)
    if(narg<2)then
      call emit_failure('cld-reconstruct requires model_id');stop 2
    endif
    cld_sigma_0=1.0_wp; cld_b=1.0_wp
    cld_rho_min=0.001_wp; cld_rho_max=0.08_wp
    cld_n_points=20
    if(narg>=3)then
      read(arg2,*,iostat=ios)cld_sigma_0
      if(ios/=0)then;call emit_failure('invalid sigma_0 for cld-reconstruct');stop 2;endif
    endif
    if(narg>=4)then
      read(arg3,*,iostat=ios)cld_b
      if(ios/=0)then;call emit_failure('invalid b for cld-reconstruct');stop 2;endif
    endif
    if(narg>=5)then
      read(arg4,*,iostat=ios)cld_rho_min
      if(ios/=0)then;call emit_failure('invalid rho_min for cld-reconstruct');stop 2;endif
    endif
    if(narg>=6)then
      read(arg5,*,iostat=ios)cld_rho_max
      if(ios/=0)then;call emit_failure('invalid rho_max for cld-reconstruct');stop 2;endif
    endif
    if(narg>=7)then
      read(arg6,*,iostat=ios)cld_n_points
      if(ios/=0)then;call emit_failure('invalid n_points for cld-reconstruct');stop 2;endif
    endif
    call cld_reconstruct_model(trim(arg1),cld_sigma_0,cld_b,cld_rho_min,cld_rho_max,cld_n_points)
  case('tov-love')
    ! Native TOV + l=2 tidal Love solver (E390-06 / M6).
    !   tov-love smooth <P_eps.csv> <central_pressure_MeV_fm3>
    !   tov-love maxwell <high_P_eps.csv> <low_P_eps.csv> <P_trans_MeV_fm3> <delta_eps_MeV_fm3> <central_pressure_MeV_fm3>
    ! Each CSV is "P,eps" (one pair per line, strictly increasing P), MeV/fm^3.
    if(narg<4)then
      call emit_failure('tov-love requires a mode and its inputs');stop 2
    endif
    select case(trim(arg1))
    case('smooth')
      if(narg/=4)then;call emit_failure('tov-love smooth requires <csv> <central_pressure>');stop 2;endif
      read(arg3,*,iostat=ios)tov_pc
      if(ios/=0)then;call emit_failure('invalid central pressure for tov-love');stop 2;endif
      call read_peps_csv(trim(arg2),tov_p_high,tov_e_high,tov_n_high,status)
      if(status/='ok')then;call emit_failure(trim(status));stop 3;endif
      call solve_tov_love_smooth(tov_n_high,tov_p_high,tov_e_high,tov_pc,tov_result)
      if(.not.tov_result%converged)then
        call emit_failure('tov-love smooth did not converge: '//trim(tov_result%status));stop 3
      endif
      call emit_tov_json('smooth',tov_result)
    case('layered','layered-target')
      call read_layer_audit_options(narg,has_layer_audit,first_failure_bounds,status)
      if(status/='ok')then;call emit_failure(trim(status));stop 2;endif
      if(arg1=='layered'.and.narg/=4.and.narg/=5)then
        call emit_failure('tov-love layered requires <CompOSE directory> <Pc> [max_dlogP]');stop 2
      endif
      if(arg1=='layered-target'.and.narg/=6.and.narg/=7)then
        call emit_failure('layered-target requires <CompOSE directory> <mass_Msun> <Pc_min> <Pc_max> [max_dlogP]');stop 2
      endif
      read(arg3,*,iostat=ios)tov_pc
      if(ios/=0)then;call emit_failure('invalid central pressure or target mass');stop 2;endif
      layer_dlogp=.02_wp
      if(narg==5)then
        read(arg4,*,iostat=ios)layer_dlogp
        if(ios/=0)then;call emit_failure('invalid maximum log-pressure step');stop 2;endif
      endif
      call read_compose(trim(arg2),eos,status)
      if(status/='ok')then;call emit_failure(trim(status));stop 3;endif
      if(eos%nT/=1.or.eos%nYq/=1.or.eos%temperature_mev/=0.or..not.eos%beta_equilibrated)then
        call emit_failure('layered solver requires a cold beta-equilibrated one-parameter table');stop 3
      endif
      if(arg1=='layered-target')then
        read(arg4,*,iostat=ios)tov_p
        if(ios/=0)then;call emit_failure('invalid lower search pressure');stop 2;endif
        read(arg5,*,iostat=ios)tov_e
        if(ios/=0)then;call emit_failure('invalid upper search pressure');stop 2;endif
        if(narg==7)then
          read(arg6,*,iostat=ios)layer_dlogp
          if(ios/=0)then;call emit_failure('invalid maximum log-pressure step');stop 2;endif
        endif
        call solve_tov_layered_target(eos_pressure(eos),eos_energy(eos),eos%iphase,tov_pc,tov_p,tov_e,layer_dlogp,tov_result)
      else
        call solve_tov_love_layered(eos_pressure(eos),eos_energy(eos),eos%iphase,tov_pc,layer_dlogp,tov_result)
      endif
      if(.not.tov_result%converged)then
        call emit_failure(trim(tov_result%status));stop 3
      endif
      call emit_tov_json(trim(arg1),tov_result,layer_interval_status(tov_result%central_pressure,has_layer_audit,first_failure_bounds))
    case('batch-smooth')
      ! Reuse the exact source table in native memory for an entire central-
      ! pressure sequence. Python only passes filenames; all TOV+Love numerical
      ! computation is performed here in Fortran, one solver instance at a time.
      if(narg/=4)then
        call emit_failure('tov-love batch-smooth requires <P_eps.csv> <central_pressures.txt>')
        stop 2
      endif
      call read_peps_csv(trim(arg2),tov_p_high,tov_e_high,tov_n_high,status)
      if(status/='ok')then;call emit_failure(trim(status));stop 3;endif
      call read_tov_pc_list(trim(arg3),tov_pc_list,tov_n_pc,status)
      if(status/='ok')then;call emit_failure(trim(status));stop 3;endif
      do i_pc=1,tov_n_pc
        call solve_tov_love_smooth(tov_n_high,tov_p_high,tov_e_high,tov_pc_list(i_pc),tov_result)
        if(.not.tov_result%converged)then
          call emit_failure('tov-love batch index '//trim(integer_text(i_pc))// &
              ' did not converge: '//trim(tov_result%status))
          stop 3
        endif
        call emit_tov_json('smooth',tov_result)
      enddo
    case('maxwell')
      if(narg/=7)then;call emit_failure('tov-love maxwell requires <high.csv> <low.csv> <P_trans> <delta_eps> <central_pressure>');stop 2;endif
      read(arg4,*,iostat=ios)tov_ptrans
      if(ios/=0)then;call emit_failure('invalid P_trans for tov-love maxwell');stop 2;endif
      read(arg5,*,iostat=ios)tov_deps
      if(ios/=0)then;call emit_failure('invalid delta_eps for tov-love maxwell');stop 2;endif
      read(arg6,*,iostat=ios)tov_pc
      if(ios/=0)then;call emit_failure('invalid central pressure for tov-love maxwell');stop 2;endif
      call read_peps_csv(trim(arg2),tov_p_high,tov_e_high,tov_n_high,status)
      if(status/='ok')then;call emit_failure(trim(status));stop 3;endif
      call read_peps_csv(trim(arg3),tov_p_low,tov_e_low,tov_n_low,status)
      if(status/='ok')then;call emit_failure(trim(status));stop 3;endif
      call solve_tov_love_maxwell(tov_n_high,tov_p_high,tov_e_high, &
                                  tov_n_low,tov_p_low,tov_e_low, &
                                  tov_ptrans,tov_deps,tov_pc,tov_result)
      if(.not.tov_result%converged)then
        call emit_failure('tov-love maxwell did not converge: '//trim(tov_result%status));stop 3
      endif
      call emit_tov_json('maxwell',tov_result)
    case default
      call emit_failure('tov-love mode must be smooth|batch-smooth|maxwell|layered|layered-target');stop 2
    end select
  case('wigner-seitz')
    ! §8: production Fortran CLI path for the Wigner-Seitz cell composition
    ! reconstruction. Reads an internal EOS directory with composition, invokes
    ! the native reconstruct_wigner_seitz_table routine, and writes a JSON
    ! provenance report (row count, valid rows, C3/C4 residuals, output hash).
    ! Returns nonzero on invalid inputs (no composition, failed checks).
    ! arg1=INPUT_INTERNAL, arg2=OUTPUT_REPORT -> narg must be 3 (action + 2 args)
    if(narg/=3)then
      call emit_failure('wigner-seitz requires INPUT_INTERNAL OUTPUT_REPORT');stop 2
    endif
    call read_internal_csv(trim(arg1)//'/eos_data.csv',trim(arg1)//'/eos_data.nml',eos,status)
    if(status/='ok')then;call emit_failure('invalid EOS input: '//trim(status));stop 3;endif
    if(.not. eos%composition_available)then
      call emit_failure('wigner-seitz requires composition-bearing EOS input; input has no composition');stop 3
    endif
    call reconstruct_wigner_seitz_table(eos,ws_states,ws_n_valid,status)
    ! The module returns an empty status on success and a message on failure.
    if(len_trim(status)/=0)then;call emit_failure(trim(status));stop 3;endif
    call write_wigner_seitz_report(trim(arg2),eos,ws_states,ws_n_valid,status)
    if(len_trim(status)==0)then
      write(*,'(a)')'{"status":"ok","operation":"wigner-seitz","n":'//integer_text(eos%n)// &
        ',"n_valid":'//integer_text(ws_n_valid)// &
        ',"n_invalid":'//integer_text(eos%n-ws_n_valid)//'}'
    else
      call emit_failure('wigner-seitz report write failed: '//trim(status));stop 3
    endif
  case('reconstruct-compo-native')
    ! Phase 7 production raw-source-to-native-CompOSE algebraic closure CLI.
    ! arg1=RAW_DIR, arg2=OUT_DIR, [arg3=RECEIPT_JSON]
    if(narg/=3 .and. narg/=4)then
      call emit_failure('reconstruct-compo-native requires RAW_DIR OUT_DIR [RECEIPT_JSON]');stop 2
    endif
    call reconstruct_compo_closure_ws(trim(arg1),trim(arg2),out,ws_max_baryon_res,ws_max_charge_res, &
                                      ws_reconstructed_rows,ws_hash_hex,status)
    if(len_trim(status)/=0)then
      call emit_failure(trim(status));stop 3
    endif
    if(out%beta_equilibrated)then
      ws_beta_str='true'
    else
      ws_beta_str='false'
    endif
    if(narg==4 .and. len_trim(arg3)>0)then
      open(newunit=ws_receipt_u,file=trim(arg3),status='replace',action='write',iostat=ws_receipt_ios)
      if(ws_receipt_ios/=0)then
        call emit_failure('reconstruct-compo-native receipt write failed: '//trim(arg3));stop 3
      endif
      write(ws_receipt_u,'(a)')'{'
      write(ws_receipt_u,'(a)')'  "status": "ok",'
      write(ws_receipt_u,'(a)')'  "operation": "reconstruct-compo-native",'
      write(ws_receipt_u,'(a)')'  "raw_dir": "'//trim(arg1)//'",'
      write(ws_receipt_u,'(a)')'  "out_dir": "'//trim(arg2)//'",'
      write(ws_receipt_u,'(a)')'  "n": '//integer_text(out%n)//','
      write(ws_receipt_u,'(a)')'  "reconstructed_rows": '//integer_text(ws_reconstructed_rows)//','
      write(ws_receipt_u,'(a)')'  "max_baryon_residual": '//real_text(ws_max_baryon_res)//','
      write(ws_receipt_u,'(a)')'  "max_charge_residual": '//real_text(ws_max_charge_res)//','
      write(ws_receipt_u,'(a)')'  "beta_equilibrated": '//trim(ws_beta_str)//','
      write(ws_receipt_u,'(a)')'  "readback_verified": true,'
      write(ws_receipt_u,'(a)')'  "output_hash": "'//trim(ws_hash_hex)//'",'
      write(ws_receipt_u,'(a)')'  "scope_note": "Algebraic free-gas C3/C4 closure preserving cluster (A,Z,Ye,Ymu) and Iphase; not a spatial Thomas-Fermi profile or variational pasta minimization."'
      write(ws_receipt_u,'(a)')'}'
      close(ws_receipt_u)
    endif
    write(*,'(a)')'{"status":"ok","operation":"reconstruct-compo-native","n":'//integer_text(out%n)// &
      ',"reconstructed_rows":'//integer_text(ws_reconstructed_rows)// &
      ',"max_baryon_residual":'//real_text(ws_max_baryon_res)// &
      ',"max_charge_residual":'//real_text(ws_max_charge_res)// &
      ',"beta_equilibrated":'//trim(ws_beta_str)// &
      ',"readback_verified":true,"output_hash":"'//trim(ws_hash_hex)//'"}'
  case default
    call emit_failure('unknown operation: '//trim(action));stop 2
  end select
contains
  function integer_array_text(values) result(s)
    integer,intent(in)::values(:)
    character(len=:),allocatable::s
    integer::j
    s='['
    do j=1,size(values)
      if(j>1)s=s//','
      s=s//trim(integer_text(values(j)))
    enddo
    s=s//']'
  end function integer_array_text
  subroutine emit_failure(message)
    character(len=*),intent(in)::message
    write(*,'(a)')'{"status":"error","message":"'//trim(message)//'"}'
  end subroutine
  function cell_json(region) result(s)
    integer,intent(in)::region
    character(len=:),allocatable::s
    associate(row=>match_report%cell_counts(region,:))
      s='{"total":'//integer_text(row(1))//',"violations":'//integer_text(row(2))// &
        ',"unresolved":'//integer_text(row(3))//',"first_bad_index":'//integer_text(row(4))//'}'
    end associate
  end function

  function moment_json() result(s)
    character(len=:),allocatable::s,u,g
    integer::j
    s=''
    associate(m=>match_report%moment)
      if(m%count==0)return
      u='[';g='['
      do j=1,m%count
        if(j>1)then;u=u//',';g=g//',';endif
        u=u//trim(real_text(real(m%u(j),wp)))
        g=g//trim(real_text(real(m%g(j),wp)))
      enddo
      s=',"moment_profile":{"u":'//u//'],"g":'//g//'],"cs2_lower":'//real_text(m%cs2_lower)// &
        ',"cs2_upper":'//real_text(m%cs2_upper)
      if(m%power>0)then
        s=s//',"peak_floor":'//real_text(m%peak_floor)//',"peak_cap":'//real_text(m%peak_cap)// &
          ',"power":'//real_text(real(m%power,wp))
      endif
      s=s//'}'
    end associate
  end function

  function match_search_json() result(s)
    character(len=:),allocatable :: s
    s=',"window_pairs_total":'//integer_text(match_report%window_pairs_total)// &
      ',"window_pairs_examined":'//integer_text(match_report%window_pairs_examined)// &
      ',"window_candidates_constructed":'//integer_text(match_report%window_candidates_constructed)// &
      ',"window_candidates_rejected":'//integer_text(match_report%window_candidates_rejected)// &
      ',"window_preferred_candidates":'//integer_text(match_report%window_preferred_candidates)// &
      ',"window_fallback_used":'//logical_text(match_report%window_fallback_used)// &
      ',"window_search_exhausted":'//logical_text(match_report%window_search_exhausted)
    s=s//',"window_export_rejected":'//integer_text(match_report%window_export_rejected)
    s=s//',"window_density_filtered":'//integer_text(match_report%window_density_filtered)
    if(match_report%density_window_active)then
      s=s//',"density_window_fm3":['//real_text(match_report%density_window(1))//','// &
        real_text(match_report%density_window(2))//']'
    else
      s=s//',"density_window_fm3":null'
    endif
    if(sum(match_report%cell_counts(:,1))>0)then
      s=s//',"cell_audit":{"crust":'//cell_json(1)//',"bridge":'//cell_json(2)// &
        ',"core":'//cell_json(3)//'}'//moment_json()
    endif
  end function match_search_json
  subroutine emit_match_failure(message)
    character(len=*),intent(in)::message
    write(*,'(a)')'{"status":"error","operation":"match-core","message":"'// &
      trim(message)//'","method":"'//trim(match_report%method)//'"'//match_search_json()//'}'
  end subroutine emit_match_failure
  subroutine emit_maxwell_failure(message)
    !! Structured failure JSON for the maxwell-transition command. Emits a
    !! stable `category` field (one of the §3/§4 terminal-outcome identifiers)
    !! alongside the free-form `message`, so the v2 Python layer can consume
    !! the category directly without text-matching. The category is computed
    !! by maxwell_status_category from the status string only (data-driven,
    !! not model-name-based).
    use compose_eos_phase_transition, only: maxwell_status_category
    character(len=*),intent(in)::message
    character(len=40)::cat
    cat=maxwell_status_category(message)
    write(*,'(a)')'{"status":"error","operation":"maxwell-transition",'// &
      '"category":"'//trim(cat)//'","message":"'//trim(message)//'"}'
  end subroutine emit_maxwell_failure
  function integer_text(i) result(s)
    integer,intent(in)::i
    character(len=32)::s
    write(s,'(i0)')i
  end function
  function real_text(x) result(s)
    real(wp),intent(in)::x
    character(len=40)::s
    write(s,'(es24.16e3)')x
  end function
  function logical_text(value) result(s)
    logical,intent(in)::value
    character(len=5)::s
    if(value)then
      s='true '
    else
      s='false'
    endif
  end function

  ! Read a "P,eps" CSV (one pair per line, MeV/fm^3) into allocatable arrays.
  subroutine read_peps_csv(path, P_arr, eps_arr, n, status)
    character(len=*), intent(in) :: path
    real(wp), allocatable, intent(out) :: P_arr(:), eps_arr(:)
    integer, intent(out) :: n
    character(len=*), intent(out) :: status
    integer :: u, ios, i
    character(len=4096) :: line
    character(len=96) :: tok(32)
    integer :: nt
    real(wp) :: pv, ev
    logical :: ok
    status = ''
    n = 0
    open(newunit=u, file=trim(path), status='old', action='read', iostat=ios)
    if(ios/=0) then; status='cannot open P,eps CSV: '//trim(path); return; endif
    do
      read(u, '(a)', iostat=ios) line
      if(ios<0) exit
      if(ios>0) then; close(u); status='error reading P,eps CSV'; return; endif
      n = n + 1
    end do
    close(u)
    if(n<2) then; status='P,eps CSV needs at least 2 rows'; return; endif
    allocate(P_arr(n), eps_arr(n))
    open(newunit=u, file=trim(path), status='old', action='read', iostat=ios)
    if(ios/=0) then; status='cannot reopen P,eps CSV'; return; endif
    do i = 1, n
      read(u, '(a)', iostat=ios) line
      if(ios/=0) then; close(u); status='unexpected EOF in P,eps CSV'; return; endif
      call split_csv_tokens(line, tok, nt)
      if(nt<2) then; close(u); status='P,eps CSV row needs 2 columns'; return; endif
      call csv_real(tok(1), pv, ok)
      if(.not. ok) then; close(u); status='invalid P in P,eps CSV'; return; endif
      call csv_real(tok(2), ev, ok)
      if(.not. ok) then; close(u); status='invalid eps in P,eps CSV'; return; endif
      P_arr(i) = pv; eps_arr(i) = ev
    end do
    close(u)
    do i = 1, n-1
      if(P_arr(i) >= P_arr(i+1)) then; status='P must be strictly increasing'; return; endif
    end do
    status = 'ok'
  end subroutine read_peps_csv

  ! Read a central-pressure vector once; fail closed on malformed input.
  ! No numerical EOS physics is evaluated in the frontend.
  subroutine read_tov_pc_list(path,values,n,status)
    character(len=*),intent(in)::path
    real(wp),allocatable,intent(out)::values(:)
    integer,intent(out)::n
    character(len=*),intent(out)::status
    integer::u,ios,i
    character(len=4096)::line
    real(wp)::value
    n=0;status='batch central-pressure file not accessible'
    open(newunit=u,file=trim(path),status='old',action='read',iostat=ios)
    if(ios/=0)return
    do
      read(u,'(a)',iostat=ios)line
      if(ios<0)exit
      if(ios>0)then
        close(u);status='batch pressure read error';return
      endif
      if(len_trim(line)==0)then
        close(u);status='batch pressure blank line forbidden';return
      endif
      n=n+1
      if(n>10000)then
        close(u);status='batch pressure count exceeds 10000';return
      endif
    enddo
    close(u)
    if(n<1)then
      status='batch pressure file has no states';return
    endif
    allocate(values(n))
    open(newunit=u,file=trim(path),status='old',action='read',iostat=ios)
    if(ios/=0)then
      status='batch pressure file reopen failure';return
    endif
    do i=1,n
      read(u,'(a)',iostat=ios)line
      if(ios/=0)then
        close(u);status='batch unexpected EOF';return
      endif
      read(line,*,iostat=ios)value
      if(ios/=0)then
        close(u);status='batch invalid pressure numeric token';return
      endif
      if(.not.ieee_is_finite(value).or.value<=0._wp)then
        close(u);status='batch pressure must be positive and finite';return
      endif
      values(i)=value
    enddo
    close(u)
    status='ok'
  end subroutine read_tov_pc_list

  subroutine read_layer_audit_options(argument_count, has_audit, bounds, message)
    integer, intent(inout) :: argument_count
    logical, intent(out) :: has_audit
    real(wp), intent(out) :: bounds(2)
    character(*), intent(out) :: message
    character(128) :: token
    integer :: j, io
    has_audit=.false.
    bounds=0
    message='ok'
    call get_command_argument(argument_count,token)
    if(token=='--audited-clean')then
      has_audit=.true.
      argument_count=argument_count-1
      return
    endif
    call get_command_argument(argument_count-2,token)
    if(token/='--first-failure')return
    message='first failing interval requires finite positive ordered pressure bounds'
    do j=1,2
      call get_command_argument(argument_count-2+j,token)
      read(token,*,iostat=io)bounds(j)
      if(io/=0)return
    enddo
    if(.not.all(ieee_is_finite(bounds)))return
    if(bounds(1)<=0.or.bounds(2)<bounds(1))return
    has_audit=.true.
    argument_count=argument_count-3
    message='ok'
  end subroutine read_layer_audit_options

  pure function layer_interval_status(pc,has_audit,bounds) result(label)
    real(wp),intent(in) :: pc,bounds(2)
    logical,intent(in) :: has_audit
    character(40) :: label
    if(.not.has_audit)then
      label='unaudited'
    else if(bounds(1)==0)then
      label='no_failed_interval_in_table'
    else if(pc>=bounds(2))then
      label='above_first_failed_interval'
    else if(pc>bounds(1))then
      label='inside_first_failed_interval'
    else
      label='below_first_failed_interval'
    endif
  end function layer_interval_status

  ! Emit the TOV+Love result as a JSON object to stdout.
  subroutine emit_tov_json(mode, r, interval_label)
    character(*), optional, intent(in) :: interval_label
    character(len=*), intent(in) :: mode
    type(tov_love_result_t), intent(in) :: r
    write(*, '(a)', advance='no') &
      '{"status":"ok","operation":"tov-love","mode":"'//trim(mode)// &
      '","converged":'//merge('true ','false',r%converged)// &
      ',"R_km":'//trim(real_text(r%r_km))// &
      ',"M_msun":'//trim(real_text(r%m_msun))// &
      ',"compactness":'//trim(real_text(r%compactness))// &
      ',"k2":'//trim(real_text(r%k2))// &
      ',"Lambda":'//trim(real_text(r%lambda_tidal))// &
      ',"y_surface":'//trim(real_text(r%y_surface))// &
      ',"central_pressure_MeV_fm3":'//trim(real_text(r%central_pressure))// &
      ',"central_eps_MeV_fm3":'//trim(real_text(r%central_eps))// &
      ',"n_steps":'//trim(integer_text(r%n_steps))// &
      ',"status_msg":"'//trim(r%status)//'"'
    if(present(interval_label))write(*,'(a)',advance='no') ',"causal_interval_status":"'//trim(interval_label)//'"'
    if(mode=='layered'.or.mode=='layered-target')then
      write(*,'(a)',advance='no') ',"has_transition":'//merge('true ','false',r%has_transition)// &
        ',"transition_count":'//trim(integer_text(r%transition_count))// &
        ',"surface_pressure_MeV_fm3":'//trim(real_text(r%surface_pressure))// &
        ',"surface_epsilon_MeV_fm3":'//trim(real_text(r%surface_epsilon))// &
        ',"surface_jump_scale":'//trim(real_text(r%surface_jump_scale))
    else if(r%has_transition) then
      write(*, '(a)', advance='no') &
        ',"has_transition":true,'// &
        '"r_transition_km":'//trim(real_text(r%r_transition_km))// &
        ',"m_transition_msun":'//trim(real_text(r%m_transition_msun))// &
        ',"p_transition_MeV_fm3":'//trim(real_text(r%p_transition_mevfm3))// &
        ',"delta_eps_MeV_fm3":'//trim(real_text(r%delta_eps_mevfm3))// &
        ',"delta_y":'//trim(real_text(r%delta_y))
    else
      write(*, '(a)', advance='no') ',"has_transition":false'
    endif
    write(*, '(a)') '}'
  end subroutine emit_tov_json

  ! CSV token splitter (comma delimiter) — minimal, no quoted-field handling.
  subroutine split_csv_tokens(line, tok, nt)
    character(len=*), intent(in) :: line
    character(len=96), intent(out) :: tok(32)
    integer, intent(out) :: nt
    integer :: i, j, start
    nt = 0; start = 1
    do i = 1, len_trim(line)
      if(line(i:i)==',') then
        if(nt>=32) return
        nt = nt + 1
        tok(nt) = adjustl(line(start:i-1))
        start = i + 1
      endif
    end do
    if(start <= len_trim(line)) then
      if(nt<32) then
        nt = nt + 1
        tok(nt) = adjustl(line(start:len_trim(line)))
      endif
    endif
  end subroutine split_csv_tokens

  subroutine csv_real(s, v, ok)
    character(len=*), intent(in) :: s
    real(wp), intent(out) :: v
    logical, intent(out) :: ok
    integer :: ios
    read(s, *, iostat=ios) v
    ok = (ios==0)
  end subroutine csv_real

  ! §8: write a JSON provenance report for the native Wigner-Seitz cell
  ! reconstruction. Records the row count, the number of valid (closure-
  ! satisfying) rows, the max |C3| and |C4| residuals, the per-row phase
  ! labels, and an output hash over the reconstructed abundance fields. This
  ! is the production-path provenance report (not a unit test).
  subroutine write_wigner_seitz_report(path, eos, states, n_valid, status)
    character(len=*), intent(in) :: path
    type(eos_data_t), intent(in) :: eos
    type(wigner_seitz_state_t), intent(in) :: states(:)
    integer, intent(in) :: n_valid
    character(len=*), intent(out) :: status
    integer :: u, i, ios
    real(wp) :: max_c3, max_c4, hash_hex
    character(len=64) :: hash_str
    max_c3 = 0._wp; max_c4 = 0._wp
    do i = 1, size(states, 1)
      if (abs(states(i)%c3_residual) > max_c3) max_c3 = abs(states(i)%c3_residual)
      if (abs(states(i)%c4_residual) > max_c4) max_c4 = abs(states(i)%c4_residual)
    end do
    call wigner_seitz_output_hash(states, n_valid, hash_str, status)
    if (len_trim(status) /= 0) return
    open(newunit=u, file=trim(path), status='replace', action='write', iostat=ios)
    if (ios /= 0) then
      status = 'cannot open output report file'; return
    endif
    write(u, '(a)') '{'
    write(u, '(a)') '  "operation": "wigner-seitz",'
    write(u, '(a,i0,a)') '  "n_rows": ', eos%n, ','
    write(u, '(a,i0,a)') '  "n_valid_rows": ', n_valid, ','
    write(u, '(a,i0,a)') '  "n_invalid_rows": ', eos%n - n_valid, ','
    write(u, '(a)') '  "closures": {'
    write(u, '(a)') '    "c3_baryon_closure": "Yn + Yp + Yh = 1",'
    write(u, '(a)') '    "c4_charge_closure": "Yp + (Z/A) Yh = Ye + Ymu",'
    write(u, '(a)') '    "max_abs_c3_residual": '//real_text(max_c3)//','
    write(u, '(a)') '    "max_abs_c4_residual": '//real_text(max_c4)
    write(u, '(a)') '  },'
    write(u, '(a)') '  "formula": {'
    write(u, '(a)') '    "yp_free": "max(0, Ye + Ymu - (Z/A)*Yh)",'
    write(u, '(a)') '    "yn_free": "1 - Yh - Yp_free",'
    write(u, '(a)') '    "note": "algebraic closure from cell geometry; not a Thomas-Fermi spatial profile or variational minimization"'
    write(u, '(a)') '  },'
    write(u, '(a)') '  "rows": ['
    do i = 1, size(states, 1)
      ! Build the row JSON as a string to avoid fragile format-string item
      ! counting; the per-row fields are 8 (i, n_b, yp_free, yn_free, c3, c4,
      ! iphase, valid). Merge with a trailing comma except for the last row.
      if (i < size(states, 1)) then
        write(u, '(a)') '    {"i":'//integer_text(i)// &
          ',"n_b_fm3":'//real_text(states(i)%n_b_fm3)// &
          ',"yp_free":'//real_text(states(i)%yp_free)// &
          ',"yn_free":'//real_text(states(i)%yn_free)// &
          ',"c3_residual":'//real_text(states(i)%c3_residual)// &
          ',"c4_residual":'//real_text(states(i)%c4_residual)// &
          ',"iphase":'//integer_text(states(i)%iphase)// &
          ',"valid":'//logical_text(states(i)%valid)//'},'
      else
        write(u, '(a)') '    {"i":'//integer_text(i)// &
          ',"n_b_fm3":'//real_text(states(i)%n_b_fm3)// &
          ',"yp_free":'//real_text(states(i)%yp_free)// &
          ',"yn_free":'//real_text(states(i)%yn_free)// &
          ',"c3_residual":'//real_text(states(i)%c3_residual)// &
          ',"c4_residual":'//real_text(states(i)%c4_residual)// &
          ',"iphase":'//integer_text(states(i)%iphase)// &
          ',"valid":'//logical_text(states(i)%valid)//'}'
      endif
    end do
    write(u, '(a)') '  ],'
    write(u, '(a)') '  "output_hash": "'//trim(hash_str)//'"'
    write(u, '(a)') '}'
    close(u)
    status = ''
  end subroutine write_wigner_seitz_report

end program compose_eos_fortran
