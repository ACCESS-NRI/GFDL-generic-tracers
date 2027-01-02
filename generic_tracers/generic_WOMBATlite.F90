!-----------------------------------------------------------------------
!
!                       PRIMARY DEVELOPERS
!
! <CONTACT EMAIL="Pearse.Buchanan@csiro.au"> Pearse Buchanan
! </CONTACT>
!
! <CONTACT EMAIL="Dougie.Squire@anu.edu.au"> Dougie Squire
! </CONTACT>
!
!
!                         OTHER CONTACTS
!
! <CONTACT EMAIL="Richard.Matear@csiro.au"> Richard Matear
! </CONTACT>
!
! <CONTACT EMAIL="Matthew.Chamberlain@csiro.au"> Matt Chamberlain
! </CONTACT>
!
!
!
! <OVERVIEW>
!  This module contains the generic version of WOMBATlite.
!  It is designed so that both GFDL Ocean models, GOLD and MOM, can use
!  it.
! </OVERVIEW>
!
! <DESCRIPTION>
!
!
!     (\___/)  .-.   .-. .--. .-..-..---.  .--. .-----.
!     / o o \  : :.-.: :: ,. :: `' :: .; :: .; :`-. .-'
!    (   "   ) : :: :: :: :: :: .. ::   .':    :  : :
!     \__ __/  : `' `' ;: :; :: :; :: .; :: :: :  : :
!               `.,`.,' `.__.':_;:_;:___.':_;:_;  :_;
!
!  World Ocean Model of Biogeochemistry And Trophic-dynamics (WOMBAT)
!
!  World Ocean Model of Biogeochemistry And Trophic-dynamics (WOMBAT) is
!  based on a NPZD (nutrient–phytoplankton–zooplankton–detritus) model.
!  This is the "lite" version of WOMBAT which includes one class each of
!  phytoplankton, zooplankton and sinking detritus, as well as nitrate
!  (NO3),  bio-available iron (Fe), dissolved inorganic carbon (DIC),
!  calcium carbonate (CaCO3), alkalinity (ALK), and oxygen (O2). Fe is
!  carried through the zooplankton and detrital pools as well.
!  Gas exchange follows OCMIP2 protocols.
! </DESCRIPTION>
!
! <INFO>
!  <REFERENCE>
!   This model is available for public use. Note that different tracers
!   may exist in different versions of the module.
!  </REFERENCE>
!
!  <DEVELOPER_NOTES>
!   This code was originally ported from WOMBAT v3 here:
!   https://github.com/mom-ocean/MOM5/tree/d7ba13a3f364ce130b6ad0ba813f01832cada7a2/src/mom5/ocean_csiro_bgc
!   using generic_BLING.F90 as a template.
!  </DEVELOPER_NOTES>
! </INFO>
!
! <NAMELIST NAME="generic_wombatlite_nml">
!  <DATA NAME="co2_calc" TYPE="character">
!   Defines the carbon equiliabration method.  Default is 'mocsy' which
!   uses the set of routines authored by J. Orr. See reference at:
!   http://ocmip5.ipsl.jussieu.fr/mocsy/index.html
!   The other option is 'ocmip2', which uses the FMS_ocmip2_co2calc routine.
!  </DATA>
!
!  <DATA NAME="do_caco3_dynamics" TYPE="logical">
!   If true, do dynamic CaCO3 precipitation, dissolution and ballasting
!  </DATA>
!
!  <DATA NAME="do_colloidal_shunt" TYPE="logical">
!   If true, do colloidal shunt and coagulation to authigenic pools
!  </DATA>
!
!  <DATA NAME="do_two_ligands" TYPE="logical">
!   If true, do two ligands (one strong, one weak) for iron complexation.
!  </DATA>
!
!  <DATA NAME="do_burial" TYPE="logical">
!   If true, permanently bury organics and CaCO3 in sediments
!  </DATA>
!
!  <DATA NAME="do_nitrogen_fixation" TYPE="logical">
!   If true, do nitrogen fixation.
!  </DATA>
!
!  <DATA NAME="do_benthic_denitrification" TYPE="logical">
!   If true, do benthic denitrification.
!  </DATA>
!
!  <DATA NAME="do_tracer_dicp" TYPE="logical">
!   If true, do carry preformed dissolved inorganic carbon (dicp) as a tracer
!  </DATA>
!
!  <DATA NAME="do_tracer_dicr" TYPE="logical">
!   If true, do carry remineralised dissolved inorganic carbon (dicr) as a tracer
!  </DATA>
!
!  <DATA NAME="do_check_n_conserve" TYPE="logical">
!   If true, check that the ecosystem model conserves nitrogen. NOTE:
!   not appropriate if dentirification, anammox and nitrogen fixation are on.
!  </DATA>
!
!  <DATA NAME="do_check_c_conserve" TYPE="logical">
!   If true, check that the ecosystem model conserves carbon
!  </DATA>
!
!  <DATA NAME="do_check_fe_conserve" TYPE="logical">
!   If true, check that the ecosystem model conserves iron
!  </DATA>
!
! </NAMELIST>
!
!-----------------------------------------------------------------------

module generic_WOMBATlite

  use field_manager_mod, only: fm_string_len
  use mpp_mod,           only: input_nml_file, mpp_error, FATAL, WARNING
  use fms_mod,           only: write_version_number, check_nml_error, stdout, stdlog
  use time_manager_mod,  only: time_type
  use constants_mod,     only: WTMCO2, WTMO2

  use g_tracer_utils, only : g_diag_type, g_tracer_type
  use g_tracer_utils, only : g_tracer_start_param_list, g_tracer_end_param_list
  use g_tracer_utils, only : g_tracer_add, g_tracer_add_param, g_tracer_set_files
  use g_tracer_utils, only : g_tracer_get_common, g_tracer_get_pointer
  use g_tracer_utils, only : g_tracer_get_values, g_tracer_set_values
  use g_tracer_utils, only : register_diag_field=>g_register_diag_field
  use g_tracer_utils, only : g_send_data

  use FMS_ocmip2_co2calc_mod, only : FMS_ocmip2_co2calc, CO2_dope_vector

  implicit none ; private

  character(len=128) :: version = '$Id$'
  character(len=128) :: tagname = '$Name$'

  character(len=fm_string_len), parameter :: mod_name     = 'generic_WOMBATlite'
  character(len=fm_string_len), parameter :: package_name = 'generic_wombatlite'

  public do_generic_WOMBATlite
  public generic_WOMBATlite_register
  public generic_WOMBATlite_init
  public generic_WOMBATlite_register_diag
  public generic_WOMBATlite_update_from_coupler
  public generic_WOMBATlite_update_from_source
  public generic_WOMBATlite_update_from_bottom
  public generic_WOMBATlite_set_boundary_values
  public generic_WOMBATlite_end

  ! The following variable for using this module is overwritten by
  ! generic_tracer_nml namelist
  logical, save :: do_generic_WOMBATlite = .false.

  real, parameter :: missing_value1 = -1.0e+10

  !=======================================================================
  ! Namelist Options
  !=======================================================================
  character(len=10) :: co2_calc  = 'mocsy' ! other option is 'ocmip2'
  logical :: do_caco3_dynamics          = .true.  ! do dynamic CaCO3 precipitation, dissolution and ballasting?
  logical :: do_colloidal_shunt         = .true.  ! do colloidal shunt and coagulation to authigenic pools?
  logical :: do_two_ligands             = .false. ! do two ligands (one strong, one weak) for iron complexation?
  logical :: do_burial                  = .true.  ! permanently bury organics and CaCO3 in sediments?
  logical :: do_nitrogen_fixation       = .true.  ! do nitrogen fixation?
  logical :: do_benthic_denitrification = .true.  ! do benthic denitrification?
  logical :: do_tracer_dicp             = .false. ! enable preformed dissolved inorganic carbon tracer, dicp?
  logical :: do_tracer_dicr             = .false. ! enable remineralised dissolved inorganic carbon tracer dicr?
  logical :: do_check_n_conserve        = .false. ! check that the N fluxes balance in the ecosystem
  logical :: do_check_c_conserve        = .false. ! check that the C fluxes balance in the ecosystem
  logical :: do_check_fe_conserve       = .false. ! check that the Fe fluxes balance in the ecosystem

  namelist /generic_wombatlite_nml/ co2_calc, do_caco3_dynamics, do_colloidal_shunt, &
                                    do_two_ligands, do_burial, do_nitrogen_fixation, do_benthic_denitrification, &
                                    do_tracer_dicp, do_tracer_dicr, &
                                    do_check_n_conserve, do_check_c_conserve, do_check_fe_conserve

  !=======================================================================
  ! This type contains all the parameters and arrays used in this module
  !=======================================================================
  type generic_WOMBATlite_type
    !-----------------------------------------------------------------------
    ! Configurable parameters
    !-----------------------------------------------------------------------
    ! See user_add_params for descriptions of each parameter
    logical :: &
        init, &
        force_update_fluxes ! Set in generic_tracer_nml

    real :: &
        Rho_0, &
        a_0, a_1, a_2, a_3, a_4, a_5, &
        b_0, b_1, b_2, b_3, c_0, &
        a1_co2, a2_co2, a3_co2, a4_co2, a5_co2, &
        a1_o2, a2_o2, a3_o2, a4_o2, a5_o2, &
        htotal_in, &
        htotal_scale_lo, &
        htotal_scale_hi, &
        sio2_surf, &
        alphabio, &
        abioa, &
        bbioa, &
        bbioh, &
        phykn, &
        phykf, &
        phykminscale, &
        phyallomexp, &
        phyminqc, &
        phymaxqc, &
        phytauqc, &
        phyoptqf, &
        phymaxqf, &
        phylmor, &
        phyqmor, &
        phybiot, &
        alphabio_tri, &
        trikf, &
        trichlc, &
        trin2c, &
        zooCingest, &
        zooCassim, &
        zooFeingest, &
        zooFeassim, &
        fgutdiss, &
        zookz, &
        zooo2efold, &
        zoogmax, &
        zooepsphy, &
        zooepsdet, &
        zoopreyswitch, &
        zprefphy, &
        zprefdet, &
        zoolmor, &
        zooqmor, &
        detqrem, &
        wdetbio, &
        wdetmax, &
        wdetphyexp, &
        wdetballast, &
        wdetzscale, &
        wcaco3, &
        caco3lrem, &
        f_inorg, &
        pic2pocmax, &
        disscal, &
        dissara, &
        dissdet, &
        ligW, &
        ligS, &
        dfefloor, &
        kscav_dfe, &
        kcoag_dfe, &
        kagg_col, &
        kagg_kcol, &
        fecolminfrac, &
        biodocbase, &
        biodocscale, &
        bottom_thickness, &
        detlrem_sed, &
        detfelrem_sed, &
        caco3lrem_sed, &
        omegamax_sed, &
        caco3rem_sedexp, &
        detsedimentmax, &
        detfesedimentmax, &
        detfesedfloor, &
        caco3sedimentmax, &
        fburymin, &
        fburyscaler, &
        fburykflux, &
        ffeburymin, &
        ffeburymax, &
        dt_npzd, &
        sal_global, &
        dic_global, &
        alk_global, &
        no3_global

    character(len=fm_string_len) :: ice_restart_file
    character(len=fm_string_len) :: ocean_restart_file
    character(len=fm_string_len) :: IC_file

    !-----------------------------------------------------------------------
    ! Arrays for surface gas fluxes
    !-----------------------------------------------------------------------
    real, dimension(:,:), allocatable :: &
        htotallo, htotalhi,  &
        sio2, &
        co2_csurf, co2_alpha, co2_sc_no, pco2_csurf, &
        o2_csurf, o2_alpha, o2_sc_no, &
        no3_vstf, dic_vstf, alk_vstf

    real, dimension(:,:,:), allocatable :: &
        htotal, &
        omega_ara, omega_cal, &
        co3, co2_star

    !-----------------------------------------------------------------------
    ! Arrays for tracer fields and source terms
    !-----------------------------------------------------------------------
    ! The prefixes "f_" refers to a "field", "j" to a volumetric rate, "b_"
    ! to a bottom flux and "p_" to a "pointer".
    real, dimension(:,:), allocatable :: &
        b_dic, &
        b_dicr, &
        b_alk, &
        b_no3, &
        b_o2, &
        b_fe, &
        det_btm, &
        detfe_btm, &
        detw_btm, &
        caco3_btm, &
        det_sed_remin, &
        det_sed_aerob, &
        det_sed_denit, &
        det_sed_burial, &
        detfe_sed_remin, &
        detfe_sed_burial, &
        caco3_sed_remin, &
        caco3_sed_burial, &
        fbury, &
        ffebury, &
        fdenit, &
        zeuphot, &
        seddep, &
        sedmask, &
        sedtemp, &
        sedsalt, &
        sedno3, &
        sedo2, &
        seddic, &
        sedalk, &
        sedhtotal, &
        sedco3, &
        sedomega_cal

    real, dimension(:,:,:), allocatable :: &
        radbio, &
        radmid, &
        radmld, &
        npp3d, &
        zsp3d, &
        phy_mumax, &
        phy_mu, &
        pchl_mu, &
        phy_kni, &
        phy_kfe, &
        phy_lpar, &
        phy_lnit, &
        phy_lfer, &
        phy_dfeupt, &
        tri_mumax, &
        tri_lfer, &
        tri_lpar, &
        nitrfix, &
        feIII, &
        felig, &
        ligK, &
        fecol, &
        fescaven, &
        fecoag2det, &
        fesources, &
        fefloorsrc, &
        fesinks, &
        phy_feupreg, &
        phy_fedoreg, &
        phygrow, &
        phymorl, &
        phymorq, &
        zooeps, &
        zooprefphy, &
        zooprefdet, &
        zoograzphy, &
        zoograzdet, &
        zoomorl, &
        zoomorq, &
        zooexcrphy, &
        zooexcrdet, &
        zooassiphy, &
        zooassidet, &
        zooegesphy, &
        zooegesdet, &
        reminr, &
        detremi, &
        detferemi, &
        pic2poc, &
        dissratcal, &
        dissratara, &
        dissratpoc, &
        zoodiss, &
        caldiss, &
        aradiss, &
        pocdiss, &
        zw, &
        zm

    real, dimension(:,:,:,:), pointer :: &
        p_dic, &
        p_dicr, &
        p_alk, &
        p_no3, &
        p_phy, &
        p_pchl, &
        p_phyfe, &
        p_zoo, &
        p_zoofe, &
        p_det, &
        p_detfe, &
        p_detw, &
        p_o2, &
        p_caco3, &
        p_fe

    real, dimension(:,:,:), pointer :: &
        p_det_sediment, &
        p_detfe_sediment, &
        p_caco3_sediment

    real, dimension(:,:,:), pointer :: &
        p_wdet, &
        p_wdetfe, &
        p_wdetw, &
        p_wcaco3

    real, dimension(:,:), pointer :: &
        p_no3_stf, &
        p_dic_stf, &
        p_alk_stf

    !-----------------------------------------------------------------------
    ! IDs for diagnostics
    !-----------------------------------------------------------------------
    ! See register_diagnostics for descriptions of each diagnostic
    integer :: &
        id_pco2 = -1, &
        id_htotal = -1, &
        id_omega_ara = -1, &
        id_omega_cal = -1, &
        id_co3 = -1, &
        id_co2_star = -1, &
        id_no3_vstf = -1, &
        id_dic_vstf = -1, &
        id_dicp_vstf = -1, &
        id_alk_vstf = -1, &
        id_radbio = -1, &
        id_radmid = -1, &
        id_radmld = -1, &
        id_phy_kni = -1, &
        id_phy_kfe = -1, &
        id_phy_lpar = -1, &
        id_phy_lnit = -1, &
        id_phy_lfer = -1, &
        id_phy_dfeupt = -1, &
        id_feIII = -1, &
        id_felig = -1, &
        id_ligK = -1, &
        id_fecol = -1, &
        id_fescaven = -1, &
        id_fecoag2det = -1, &
        id_fesources = -1, &
        id_fefloorsrc = -1, &
        id_fesinks = -1, &
        id_phy_feupreg = -1, &
        id_phy_fedoreg = -1, &
        id_phygrow = -1, &
        id_phymorl = -1, &
        id_phymorq = -1, &
        id_zooeps = -1, &
        id_zooprefphy = -1, &
        id_zooprefdet = -1, &
        id_zoograzphy = -1, &
        id_zoograzdet = -1, &
        id_zoomorl = -1, &
        id_zoomorq = -1, &
        id_zooexcrphy = -1, &
        id_zooexcrdet = -1, &
        id_zooassiphy = -1, &
        id_zooassidet = -1, &
        id_zooegesphy = -1, &
        id_zooegesdet = -1, &
        id_reminr = -1, &
        id_detremi = -1, &
        id_detferemi = -1, &
        id_pic2poc = -1, &
        id_dissratcal = -1, &
        id_dissratara = -1, &
        id_dissratpoc = -1, &
        id_zoodiss = -1, &
        id_caldiss = -1, &
        id_aradiss = -1, &
        id_pocdiss = -1, &
        id_phy_mumax = -1, &
        id_phy_mu = -1, &
        id_pchl_mu = -1, &
        id_npp3d = -1, &
        id_zsp3d = -1, &
        id_tri_mumax = -1, &
        id_tri_lfer = -1, &
        id_tri_lpar = -1, &
        id_nitrfix = -1, &
        id_det_sed_remin = -1, &
        id_det_sed_aerob = -1, &
        id_det_sed_denit = -1, &
        id_det_sed_depst = -1, &
        id_det_sed_burial = -1, &
        id_fbury = -1, &
        id_ffebury = -1, &
        id_fdenit = -1, &
        id_detfe_sed_remin = -1, &
        id_detfe_sed_depst = -1, &
        id_detfe_sed_burial = -1, &
        id_caco3_sed_remin = -1, &
        id_caco3_sed_depst = -1, &
        id_caco3_sed_burial = -1, &
        id_zeuphot = -1, &
        id_seddep = -1, &
        id_sedmask = -1, &
        id_sedtemp = -1, &
        id_sedsalt = -1, &
        id_sedno3 = -1, &
        id_sedo2 = -1, &
        id_seddic = -1, &
        id_sedalk = -1, &
        id_sedhtotal = -1, &
        id_sedco3 = -1, &
        id_sedomega_cal = -1

  end type generic_WOMBATlite_type

  type(generic_WOMBATlite_type), save :: wombat

  ! An auxiliary type for storing varible names
  type, public :: vardesc
    character(len=fm_string_len) :: name     ! The variable name in a NetCDF file.
    character(len=fm_string_len) :: longname ! The long name of that variable.
    character(len=1)             :: hor_grid ! The hor. grid:  u, v, h, q, or 1.
    character(len=1)             :: z_grid   ! The vert. grid:  L, i, or 1.
    character(len=1)             :: t_grid   ! The time description: s, a, m, or 1.
    character(len=fm_string_len) :: units    ! The dimensions of the variable.
    character(len=1)             :: mem_size ! The size in memory: d or f.
  end type vardesc

  type(CO2_dope_vector) :: CO2_dope_vec

  contains

  !#######################################################################
  !
  ! <SUBROUTINE NAME="generic_WOMBATlite_register">
  !  <OVERVIEW>
  !   Register the generic WOMBATlite module
  !  </OVERVIEW>
  !
  !  <DESCRIPTION>
  !   This subroutine reads and checks the WOMBATlite namelist and adds all
  !   WOMBATlite tracers via subroutine user_add_tracers()
  !  </DESCRIPTION>
  !
  !  <TEMPLATE>
  !   call generic_WOMBATlite_register(tracer_list, force_update_fluxes)
  !  </TEMPLATE>
  !
  !  <IN NAME="tracer_list" TYPE="type(g_tracer_type), pointer">
  !   Pointer to the head of generic tracer list.
  !  </IN>
  ! </SUBROUTINE>
  !
  subroutine generic_WOMBATlite_register(tracer_list)
    type(g_tracer_type), pointer, intent(in) :: tracer_list

    integer                                 :: ierr
    integer                                 :: io_status
    integer                                 :: stdoutunit, stdlogunit
    character(len=fm_string_len), parameter :: sub_name = 'generic_WOMBATlite_register'
    character(len=256), parameter           :: error_header = &
        '==>Error from ' // trim(mod_name) // '(' // trim(sub_name) // '): '
    character(len=256), parameter           :: warn_header =  &
        '==>Warning from ' // trim(mod_name) // '(' // trim(sub_name) // '): '
    character(len=256), parameter           :: note_header =  &
        '==>Note from ' // trim(mod_name) // '(' // trim(sub_name) // '): '

    ! Provide for namelist over-ride
    ! This needs to go before user_add_tracers in order to allow the namelist
    ! settings to switch tracers on and off.
    stdoutunit = stdout(); stdlogunit = stdlog()

    read (input_nml_file, nml=generic_wombatlite_nml, iostat=io_status)
    ierr = check_nml_error(io_status, 'generic_wombatlite_nml')

    write (stdoutunit,'(/)')
    write (stdoutunit, generic_wombatlite_nml)
    write (stdlogunit, generic_wombatlite_nml)

    if (trim(co2_calc) == 'ocmip2') then
      write (stdoutunit,*) trim(note_header), 'Using FMS OCMIP2 CO2 routine'
    else if (trim(co2_calc) == 'mocsy') then
      write (stdoutunit,*) trim(note_header), 'Using Mocsy CO2 routine'
    else
      call mpp_error(FATAL,"Unknown co2_calc option specified in generic_wombatlite_nml")
    endif

    if (do_caco3_dynamics) then
      write (stdoutunit,*) trim(note_header), &
          'Doing dynamic CaCO3 precipitation, dissolution and ballasting'
    endif

    if (do_colloidal_shunt) then
      write (stdoutunit,*) trim(note_header), &
          'Doing colloidal shunt and coagulation to authigenic pools'
    endif

    if (do_two_ligands) then
      write (stdoutunit,*) trim(note_header), &
          'Using two ligands (one strong, one weak) for iron complexation'
    endif

    if (do_burial) then
      write (stdoutunit,*) trim(note_header), &
          'Permanently burying organics and CaCO3 in sediments'
    endif

    if (do_nitrogen_fixation) then
      write (stdoutunit,*) trim(note_header), &
          'Doing nitrogen fixation'
    endif

    if (do_benthic_denitrification) then
      write (stdoutunit,*) trim(note_header), &
          'Doing benthic denitrification'
    endif

    if (do_tracer_dicp) then
      write (stdoutunit,*) trim(note_header), &
          'Including preformed dissolved inorganic carbon tracer, dicp'
    endif

    if (do_tracer_dicr) then
      write (stdoutunit,*) trim(note_header), &
          'Including remineralised dissolved inorganic carbon tracer, dicr'
    endif

    if (do_nitrogen_fixation .or. do_benthic_denitrification) then
      write (stdoutunit,*) trim(note_header), &
          'Nitrogen cycle has one or more of the following: nitrogen fixation, benthic denitrification'
      if (do_check_n_conserve) then
        call mpp_error(FATAL, "do_check_n_conserve = .true. is going to fail because the N cycle is open")
      endif
    endif

    if (do_check_c_conserve) then
      write (stdoutunit,*) trim(note_header), &
          'Checking that the ecosystem model conserves carbon'
    endif

    if (do_check_fe_conserve) then
      write (stdoutunit,*) trim(note_header), &
          'Checking that the ecosystem model conserves iron'
    endif

    ! Specify all prognostic and diagnostic tracers of this modules.
    call user_add_tracers(tracer_list)

  end subroutine generic_WOMBATlite_register

  !#######################################################################
  !
  ! <SUBROUTINE NAME="generic_WOMBATlite_init">
  !  <OVERVIEW>
  !   Initialize the generic WOMBATlite module
  !  </OVERVIEW>
  !
  !  <DESCRIPTION>
  !   This subroutine: adds all the WOMBATlite tracers to the list of
  !   generic tracers passed to it via utility subroutine g_tracer_add();
  !   adds all the parameters used by this module via utility subroutine
  !   g_tracer_add_param(); and allocates all work arrays used in the
  !   module.
  !  </DESCRIPTION>
  !
  !  <TEMPLATE>
  !   call generic_WOMBATlite_init(tracer_list, force_update_fluxes)
  !  </TEMPLATE>
  !
  !  <IN NAME="tracer_list" TYPE="type(g_tracer_type), pointer">
  !   Pointer to the head of generic tracer list.
  !  </IN>
  !
  !  <IN NAME="force_update_fluxes" TYPE="logical">
  !   Flag to force update the fluxes every timestep. This maybe be
  !   necessary in situations where the column_physics (update_from_source)
  !   is not called every timestep such as when MOM6
  !   THERMO_SPANS_COUPLING=True
  !  </IN>
  ! </SUBROUTINE>
  !
  subroutine generic_WOMBATlite_init(tracer_list, force_update_fluxes)
    type(g_tracer_type), pointer, intent(in) :: tracer_list
    logical, intent(in)                      :: force_update_fluxes

    character(len=fm_string_len), parameter :: sub_name = 'generic_WOMBATlite_init'

    wombat%force_update_fluxes = force_update_fluxes

    call write_version_number( version, tagname )

    ! Specify and initialize all parameters used by this package
    call user_add_params

    ! Allocate all the private work arrays used by this module.
    call user_allocate_arrays

  end subroutine generic_WOMBATlite_init

  !#######################################################################
  !
  ! <SUBROUTINE NAME="generic_WOMBATlite_register_diag">
  !  <OVERVIEW>
  !   Register diagnostic fields to be used in this module.
  !  </OVERVIEW>
  !
  !  <DESCRIPTION>
  !   Register diagnostic fields to be used in this module. Note that the
  !   tracer fields are automatically registered in user_add_tracers. User
  !   adds only diagnostics for fields that are not a member of
  !   g_tracer_type
  !  </DESCRIPTION>
  !
  !  <TEMPLATE>
  !   call generic_WOMBATlite_register_diag(diag_list)
  !  </TEMPLATE>
  !
  !  <IN NAME="g_diag_type" TYPE="type(g_diag_type), pointer">
  !   Pointer to the head of generic diag list. Currently, this is not
  !   actually used.
  !  </IN>
  ! </SUBROUTINE>
  !
  subroutine generic_WOMBATlite_register_diag(diag_list)
    type(g_diag_type), pointer, intent(in) :: diag_list ! dts: this is not actually used

    type(vardesc)   :: vardesc_temp
    integer         :: isc, iec, jsc, jec, isd, ied, jsd, jed, nk, ntau, axes(3)
    type(time_type) :: init_time

    call g_tracer_get_common(isc, iec, jsc, jec, isd, ied, jsd, jed, nk, ntau, &
        axes=axes, init_time=init_time)

    !=======================================================================
    ! Register all diagnostics in this module
    !=======================================================================
    !
    ! The following vardesc types contain a package of metadata about each
    ! tracer, including, in order, the following elements: name; longname;
    ! horizontal staggering ('h') for collocation with thickness points;
    ! vertical staggering ('L') for a layer variable ; temporal staggering
    ! ('s' for snapshot) ; units; and precision in non-restart output files
    ! ('f' for 32-bit float or 'd' for 64-bit doubles). For most tracers, only
    ! the name, longname and units should be changed.
    !
    ! Niki: The register_diag_field interface needs to be extended to take the
    ! MOM6 axes_grp as argument instead of this integer array axes_grp%handle.
    ! Currently the actual MOM6 diag axes is chosen to be T or Tl based on the
    ! size of the axes argument, 2 or 3. The actual values of these axes
    ! argument are not used, only their size is checked to determine the diag
    ! axes! This is not correct since axesTi and axesTl are both of size 3,
    ! likewise there are many axes of size 2. To accomodate axesTi with the
    ! least amount of code modification we can set and check for an input
    ! array of size 1.

    !=======================================================================
    ! Surface flux diagnostics
    !=======================================================================
    !
    ! dts: other gas exchange diagnostics are available via the "ocean_flux",
    ! "ocean_sfc", "atmos_sfc" diagnostic module_names
    vardesc_temp = vardesc( &
        'pco2', 'Surface aqueous partial pressure of CO2', 'h', '1', 's', 'uatm', 'f')
    wombat%id_pco2 = register_diag_field(package_name, vardesc_temp%name, axes(1:2), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'htotal', 'H+ concentration', 'h', 'L', 's', 'mol/kg', 'f')
    wombat%id_htotal = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'omega_ara', 'Saturation state of aragonite', 'h', 'L', 's', ' ', 'f')
    wombat%id_omega_ara = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'omega_cal', 'Saturation state of calcite', 'h', 'L', 's', ' ', 'f')
    wombat%id_omega_cal = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'co3', 'Carbonate ion concentration', 'h', 'L', 's', 'mol/kg', 'f')
    wombat%id_co3 = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'co2_star', 'CO2* (CO2(g) + H2CO3)) concentration', 'h', 'L', 's', 'mol/kg', 'f')
    wombat%id_co2_star = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'no3_vstf', 'Virtual flux of nitrate into ocean due to salinity restoring/correction', &
        'h', '1', 's', 'mol/m^2/s', 'f')
    wombat%id_no3_vstf = register_diag_field(package_name, vardesc_temp%name, axes(1:2), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'dic_vstf', 'Virtual flux of dissolved inorganic carbon into ocean due to '// &
        'salinity restoring/correction', 'h', '1', 's', 'mol/m^2/s', 'f')
    wombat%id_dic_vstf = register_diag_field(package_name, vardesc_temp%name, axes(1:2), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    if (do_tracer_dicp) then
      vardesc_temp = vardesc( &
          'dicp_vstf', 'Virtual flux of preformed dissolved inorganic carbon into ocean due to '// &
          'salinity restoring/correction', 'h', '1', 's', 'mol/m^2/s', 'f')
      wombat%id_dicp_vstf = register_diag_field(package_name, vardesc_temp%name, axes(1:2), &
          init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)
    endif

    vardesc_temp = vardesc( &
        'alk_vstf', 'Virtual flux of alkalinity into ocean due to salinity restoring/correction', &
        'h', '1', 's', 'mol/m^2/s', 'f')
    wombat%id_alk_vstf = register_diag_field(package_name, vardesc_temp%name, axes(1:2), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    !=======================================================================
    ! Tracer and source term diagnostics
    !=======================================================================
    vardesc_temp = vardesc( &
        'radbio', 'Photosynthetically active radiation available for phytoplankton growth', &
        'h', 'L', 's', 'W m-2', 'f')
    wombat%id_radbio = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'radmid', 'Photosynthetically active radiation at centre point of grid cell', &
        'h', 'L', 's', 'W m-2', 'f')
    wombat%id_radmid = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'radmld', 'Photosynthetically active radiation averaged in mixed layer', &
        'h', 'L', 's', 'W m-2', 'f')
    wombat%id_radmld = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'det_sed_remin', 'Rate of remineralisation of detritus in accumulated sediment', &
        'h', '1', 's', 'molC/m^2/s', 'f')
    wombat%id_det_sed_remin = register_diag_field(package_name, vardesc_temp%name, axes(1:2), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'det_sed_aerob', 'Rate of oxic remineralisation of detritus in accumulated sediment', &
        'h', '1', 's', 'molC/m^2/s', 'f')
    wombat%id_det_sed_aerob = register_diag_field(package_name, vardesc_temp%name, axes(1:2), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'det_sed_denit', 'Rate of denitrification (NO3 consumption) in accumulated sediment', &
        'h', '1', 's', 'molN/m^2/s', 'f')
    wombat%id_det_sed_denit = register_diag_field(package_name, vardesc_temp%name, axes(1:2), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'det_sed_depst', 'Rate of deposition of detritus to sediment at base of water column', &
        'h', '1', 's', 'mol/m^2/s', 'f')
    wombat%id_det_sed_depst = register_diag_field(package_name, vardesc_temp%name, axes(1:2), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'det_sed_burial', 'Rate of burial of detritus within sediment at base of water column', &
        'h', '1', 's', 'mol/m^2/s', 'f')
    wombat%id_det_sed_burial = register_diag_field(package_name, vardesc_temp%name, axes(1:2), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'fbury', 'Fraction of deposited detritus permanently buried beneath sediment', &
        'h', '1', 's', '[0-1]', 'f')
    wombat%id_fbury = register_diag_field(package_name, vardesc_temp%name, axes(1:2), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'ffebury', 'Fraction of deposited iron permanently buried beneath sediment', &
        'h', '1', 's', '[0-1]', 'f')
    wombat%id_ffebury = register_diag_field(package_name, vardesc_temp%name, axes(1:2), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'fdenit', 'Fraction of detritus remineralised via denitrification', &
        'h', '1', 's', '[0-1]', 'f')
    wombat%id_fdenit = register_diag_field(package_name, vardesc_temp%name, axes(1:2), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'detfe_sed_remin', 'Rate of remineralisation of detrital iron in accumulated sediment', &
        'h', '1', 's', 'mol/m^2/s', 'f')
    wombat%id_detfe_sed_remin = register_diag_field(package_name, vardesc_temp%name, axes(1:2), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'detfe_sed_depst', 'Rate of deposition of detrital iron to sediment at base of water column', &
        'h', '1', 's', 'molFe/m^2/s', 'f')
    wombat%id_detfe_sed_depst = register_diag_field(package_name, vardesc_temp%name, axes(1:2), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'detfe_sed_burial', 'Rate of burial of detrital iron within sediment at base of water column', &
        'h', '1', 's', 'molFe/m^2/s', 'f')
    wombat%id_detfe_sed_burial = register_diag_field(package_name, vardesc_temp%name, axes(1:2), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'caco3_sed_remin', 'Rate of remineralisation of CaCO3 in accumulated sediment', &
        'h', '1', 's', 'mol/m^2/s', 'f')
    wombat%id_caco3_sed_remin = register_diag_field(package_name, vardesc_temp%name, axes(1:2), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'caco3_sed_depst', 'Rate of deposition of CaCO3 to sediment at base of water column', &
        'h', '1', 's', 'mol/m^2/s', 'f')
    wombat%id_caco3_sed_depst = register_diag_field(package_name, vardesc_temp%name, axes(1:2), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'caco3_sed_burial', 'Rate of burial of CaCO3 within sediment at base of water column', &
        'h', '1', 's', 'mol/m^2/s', 'f')
    wombat%id_caco3_sed_burial = register_diag_field(package_name, vardesc_temp%name, axes(1:2), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'npp3d', 'Net primary productivity', 'h', 'L', 's', 'mol/kg/s', 'f')
    wombat%id_npp3d = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'zsp3d', 'Zooplankton secondary productivity', 'h', 'L', 's', 'mol/kg/s', 'f')
    wombat%id_zsp3d = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'phy_mumax', 'Maximum growth rate of phytoplankton', 'h', 'L', 's', '/s', 'f')
    wombat%id_phy_mumax = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'phy_mu', 'Realised growth rate of phytoplankton', 'h', 'L', 's', '/s', 'f')
    wombat%id_phy_mu = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'pchl_mu', 'Realised growth rate of phytoplankton chlorophyll', 'h', 'L', 's', 'mol/kg/s', 'f')
    wombat%id_pchl_mu = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'phy_lpar', 'Limitation of phytoplankton by light', 'h', 'L', 's', '[0-1]', 'f')
    wombat%id_phy_lpar = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'phy_kni', 'Half-saturation coefficient of nitrogen uptake by phytoplankton', 'h', 'L', 's', 'mmol/m3', 'f')
    wombat%id_phy_kni = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'phy_kfe', 'Half-saturation coefficient of iron uptake by phytoplankton', 'h', 'L', 's', 'umol/m3', 'f')
    wombat%id_phy_kfe = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'phy_lnit', 'Limitation of phytoplankton by nitrogen', 'h', 'L', 's', '[0-1]', 'f')
    wombat%id_phy_lnit = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'phy_lfer', 'Limitation of phytoplankton by iron', 'h', 'L', 's', '[0-1]', 'f')
    wombat%id_phy_lfer = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'phy_dfeupt', 'Uptake of dFe by phytoplankton', 'h', 'L', 's', 'mol/kg/s', 'f')
    wombat%id_phy_dfeupt = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'tri_mumax', 'Maximum growth rate of trichodesmium', 'h', 'L', 's', '/s', 'f')
    wombat%id_tri_mumax = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'tri_lfer', 'Limitation of trichodesmium growth by iron', 'h', 'L', 's', '[0-1]', 'f')
    wombat%id_tri_lfer = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'tri_lpar', 'Limitation of trichodesmium growth by light', 'h', 'L', 's', '[0-1]', 'f')
    wombat%id_tri_lpar = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'nitrfix', 'Nitrogen fixation rate', 'h', 'L', 's', 'molN/kg/s', 'f')
    wombat%id_nitrfix = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'feIII', 'free iron (Fe3+)', 'h', 'L', 's', 'molFe/kg', 'f')
    wombat%id_feIII = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'ligK', 'Ligand stability constant', 'h', 'L', 's', 'L/mol', 'f')
    wombat%id_ligK = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'felig', 'ligand-bound dissolved iron', 'h', 'L', 's', 'molFe/kg', 'f')
    wombat%id_felig = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'fecol', 'Colloidal dissolved iron', 'h', 'L', 's', 'molFe/kg', 'f')
    wombat%id_fecol = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'fescaven', 'Scavenging of free Fe onto detritus (organic + inorganic)', 'h', 'L', 's', 'molFe/kg/s', 'f')
    wombat%id_fescaven = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'fecoag2det', 'Coagulation of colloidal dFe onto detritus', 'h', 'L', 's', 'molFe/kg/s', 'f')
    wombat%id_fecoag2det = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'fesources', 'Total source of dFe in water column', 'h', 'L', 's', 'molFe/kg/s', 'f')
    wombat%id_fesources = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'fefloorsrc', 'Source of dFe from the imposed dFe floor', 'h', 'L', 's', 'molFe/kg/s', 'f')
    wombat%id_fefloorsrc = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'fesinks', 'Total sink of dFe in water column', 'h', 'L', 's', 'molFe/kg/s', 'f')
    wombat%id_fesinks = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'phy_feupreg', 'Factor up regulation of dFe uptake by phytoplankton', 'h', 'L', 's', ' ', 'f')
    wombat%id_phy_feupreg = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
      'phy_fedoreg', 'Factor down regulation of dFe uptake by phytoplankton', 'h', 'L', 's', ' ', 'f')
    wombat%id_phy_fedoreg = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'phygrow', 'Growth of phytoplankton', 'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_phygrow = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'phymorl', 'Linear mortality of phytoplankton', 'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_phymorl = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'phymorq', 'Quadratic mortality of phytoplankton', 'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_phymorq = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'zooeps', 'Zooplankton community-wide prey capture rate coefficient', 'h', 'L', 's', 'm^6/mmolC^2/s', 'f')
    wombat%id_zooeps = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'zooprefphy', 'Dietary fraction of phytoplankton in zooplankton grazing', 'h', 'L', 's', '[0-1]', 'f')
    wombat%id_zooprefphy = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'zooprefdet', 'Dietary fraction detritus in zooplankton grazing', 'h', 'L', 's', '[0-1]', 'f')
    wombat%id_zooprefdet = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'zoograzphy', 'Grazing rate of zooplankton on phytoplankton', 'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_zoograzphy = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'zoograzdet', 'Grazing rate of zooplankton on detritus', 'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_zoograzdet = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'zoomorl', 'Linear mortality of zooplankton', 'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_zoomorl = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'zoomorq', 'Quadratic mortality of zooplankton', 'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_zoomorq = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'zooexcrphy', 'Excretion rate of zooplankton eating phytoplankton', 'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_zooexcrphy = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'zooexcrdet', 'Excretion rate of zooplankton eating detritus', 'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_zooexcrdet = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'zooassiphy', 'Assimilation into biomass of zooplankton feeding on phytoplankton', 'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_zooassiphy = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'zooassidet', 'Assimilation into biomass of zooplankton feeding on detritus', 'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_zooassidet = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'zooegesphy', 'Egestion of zooplankton feeding on phytoplankton', 'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_zooegesphy = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'zooegesdet', 'Egestion of zooplankton feeding on detritus', 'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_zooegesdet = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'reminr', 'Rate of remineralisation', 'h', 'L', 's', '(mmolC/m3)-1/s', 'f')
    wombat%id_reminr = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'detremi', 'Remineralisation of detritus', 'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_detremi = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'detferemi', 'Remineralisation of detrital iron', 'h', 'L', 's', 'molFe/kg/s', 'f')
    wombat%id_detferemi = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'pic2poc', 'Inorganic (CaCO3) to organic carbon ratio', 'h', 'L', 's', ' ', 'f')
    wombat%id_pic2poc = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'dissratcal', 'Dissolution rate of Calcite CaCO3', 'h', 'L', 's', '/s', 'f')
    wombat%id_dissratcal = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'dissratara', 'Dissolution rate of Aragonite CaCO3', 'h', 'L', 's', '/s', 'f')
    wombat%id_dissratara = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'dissratpoc', 'Dissolution rate of CaCO3 due to POC remin', 'h', 'L', 's', '/s', 'f')
    wombat%id_dissratpoc = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'zoodiss', 'Dissolution of CaCO3 due to zooplankton grazing', 'h', 'L', 's', 'molCaCO3/kg/s', 'f')
    wombat%id_zoodiss = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'caldiss', 'Dissolution of Calcite CaCO3', 'h', 'L', 's', 'molCaCO3/kg/s', 'f')
    wombat%id_caldiss = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'aradiss', 'Dissolution of Aragonite CaCO3', 'h', 'L', 's', 'molCaCO3/kg/s', 'f')
    wombat%id_aradiss = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'pocdiss', 'Dissolution of CaCO3 due to POC remin', 'h', 'L', 's', 'molCaCO3/kg/s', 'f')
    wombat%id_pocdiss = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'zeuphot', 'Depth of the euphotic zone (%1 incident light)', 'h', '1', 's', 'm', 'f')
    wombat%id_zeuphot = register_diag_field(package_name, vardesc_temp%name, axes(1:2), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'seddep', 'Depth of the bottom layer', 'h', '1', 's', 'm', 'f')
    wombat%id_seddep = register_diag_field(package_name, vardesc_temp%name, axes(1:2), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'sedmask', 'Mask of active sediment points', 'h', '1', 's', ' ', 'f')
    wombat%id_sedmask = register_diag_field(package_name, vardesc_temp%name, axes(1:2), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'sedtemp', 'Temperature in the bottom layer', 'h', '1', 's', 'deg C', 'f')
    wombat%id_sedtemp = register_diag_field(package_name, vardesc_temp%name, axes(1:2), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'sedsalt', 'Salinity in the bottom layer', 'h', '1', 's', 'psu', 'f')
    wombat%id_sedsalt = register_diag_field(package_name, vardesc_temp%name, axes(1:2), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'sedno3', 'Nitrate concentration in the bottom layer', 'h', '1', 's', 'mol/kg', 'f')
    wombat%id_sedno3 = register_diag_field(package_name, vardesc_temp%name, axes(1:2), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'sedo2', 'Oxygen concentration in the bottom layer', 'h', '1', 's', 'mol/kg', 'f')
    wombat%id_sedo2 = register_diag_field(package_name, vardesc_temp%name, axes(1:2), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'seddic', 'Dissolved inorganic carbon concentration in the bottom layer', 'h', '1', 's', 'mol/kg', 'f')
    wombat%id_seddic = register_diag_field(package_name, vardesc_temp%name, axes(1:2), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'sedalk', 'Alkalinity concentration in the bottom layer', 'h', '1', 's', 'mol/kg', 'f')
    wombat%id_sedalk = register_diag_field(package_name, vardesc_temp%name, axes(1:2), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'sedhtotal', 'H+ ion concentration in the bottom layer', 'h', '1', 's', 'mol/kg', 'f')
    wombat%id_sedhtotal = register_diag_field(package_name, vardesc_temp%name, axes(1:2), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'sedco3', 'CO3 ion concentration in the bottom layer', 'h', '1', 's', 'mol/kg', 'f')
    wombat%id_sedco3 = register_diag_field(package_name, vardesc_temp%name, axes(1:2), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'sedomega_cal', 'Calcite saturation state in the bottom layer', 'h', '1', 's', ' ', 'f')
    wombat%id_sedomega_cal = register_diag_field(package_name, vardesc_temp%name, axes(1:2), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

  end subroutine generic_WOMBATlite_register_diag

  !#######################################################################
  !
  ! This is an internal sub, not a public interface.
  ! Add all the parameters to be used in this module.
  !
  subroutine user_add_params

    !=======================================================================
    ! Specify all parameters used in this modules.
    !=======================================================================
    !
    ! Add the known experimental parameters used for calculations in this
    ! module. All the g_tracer_add_param calls must happen between
    ! g_tracer_start_param_list and g_tracer_end_param_list calls. This
    ! implementation enables runtime overwrite via field_table.
    ! dts: Note, some parameters are required by the user_add_tracers routine
    ! which is run _before_ this one. Those parameters are added in
    ! user_add_tracers.

    ! User adds one call for each parameter below with the template
    ! g_tracer_add_param(name, variable,  default_value)
    call g_tracer_start_param_list(package_name)

    !=======================================================================
    ! General parameters
    !=======================================================================
    !
    ! dts: This was copied from BLING to enable calculation of surface flux
    ! terms when the update_from_source routine is commented out for
    ! debugging.
    call g_tracer_add_param('init', wombat%init, .false. )

    ! Average density of sea water [kg/m^3]
    !-----------------------------------------------------------------------
    ! Rho_0 is used in the Boussinesq approximation to calculations of
    ! pressure and pressure gradients, in units of kg m-3.
    call g_tracer_add_param('Rho_0', wombat%Rho_0, 1035.0)

    !=======================================================================
    ! Surface gas flux parameters
    !=======================================================================

    ! Coefficients for O2 saturation [1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('a_0', wombat%a_0, 2.00907)
    call g_tracer_add_param('a_1', wombat%a_1, 3.22014)
    call g_tracer_add_param('a_2', wombat%a_2, 4.05010)
    call g_tracer_add_param('a_3', wombat%a_3, 4.94457)
    call g_tracer_add_param('a_4', wombat%a_4, -2.56847e-01)
    call g_tracer_add_param('a_5', wombat%a_5, 3.88767)
    call g_tracer_add_param('b_0', wombat%b_0, -6.24523e-03)
    call g_tracer_add_param('b_1', wombat%b_1, -7.37614e-03)
    call g_tracer_add_param('b_2', wombat%b_2, -1.03410e-02)
    call g_tracer_add_param('b_3', wombat%b_3, -8.17083e-03)
    call g_tracer_add_param('c_0', wombat%c_0, -4.88682e-07)

    ! Schmidt number coefficients [1]
    !-----------------------------------------------------------------------
    ! Compute the Schmidt number of CO2 in seawater using the
    ! formulation proposed by Wanninkhof (2014, Limnology and Oceanography: Methods, 12, 351-362)
    call g_tracer_add_param('a1_co2', wombat%a1_co2,  2116.8)
    call g_tracer_add_param('a2_co2', wombat%a2_co2, -136.25)
    call g_tracer_add_param('a3_co2', wombat%a3_co2,  4.7353)
    call g_tracer_add_param('a4_co2', wombat%a4_co2, -0.092307)
    call g_tracer_add_param('a5_co2', wombat%a5_co2,  0.0007555)

    ! Compute the Schmidt number of O2 in seawater using the
    ! formulation proposed by Wanninkhof (2014, Limnology and Oceanography: Methods, 12, 351-362)
    call g_tracer_add_param('a1_o2', wombat%a1_o2, 1920.4)
    call g_tracer_add_param('a2_o2', wombat%a2_o2, -135.6)
    call g_tracer_add_param('a3_o2', wombat%a3_o2, 5.2122)
    call g_tracer_add_param('a4_o2', wombat%a4_o2, -0.10939)
    call g_tracer_add_param('a5_o2', wombat%a5_o2, 0.00093777)

    ! Initial H+ concentration [mol/kg]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('htotal_in', wombat%htotal_in, 1.e-8) ! dts: default conc from COBALT

    ! Scale factor to set lower limit of htotal range [1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('htotal_scale_lo', wombat%htotal_scale_lo, 0.1)

    ! Scale factor to set upper limit of htotal range [1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('htotal_scale_hi', wombat%htotal_scale_hi, 100.0)

    ! Global average surface concentration of inorganic silicate [mol/kg]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('sio2_surf', wombat%sio2_surf, 35.0e-3 / 1035.0)

    !=======================================================================
    ! NPZD parameters
    !=======================================================================
    ! dts: note the parameter units and default values are as used by WOMBAT
    ! v3 in ACCESS-OM2 and ACCESS-ESM1.5. Unit conversions are done
    ! internally to account for the different units carried in this generic
    ! version of WOMBATlite.

    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~!
    !~~~~~~~~~~~~~~~~~~~~~~~ Phytoplankton ~~~~~~~~~~~~~~~~~~~~~~~!

    ! Initial slope of P-I curve [mol C (mol Chl)-1 (W m-2)-1]
    !-----------------------------------------------------------------------
    ! Values of chlorophyll-specific P-I slopes in units of mg C (mg Chl)-1
    !  hour-1 (µmol photons m-2 s-1)-1] typically fall within a range of:
    !  0.006 - 0.103  [Chakraborty et al., 2017 J. Geophys Res Oceans]
    !  0.002 - 0.182  [Bouman et al., 2020 Philos Trans A Maths Phys Eng Sci]
    !  0.047 ± 0.004  [Valdez-Holguin et al., 1998 CalCOFI report]
    !  0.007 - 0.087  [Fineko et al., 2002 Marine Biology; references therein]
    ! These values convert to:
    !  [0.66 - 11.39], [0.22 - 20.13], [5.20 ± 0.44], [0.77 - 9.62]
    ! mg C (mg Chl) (W m-2)-1.
    call g_tracer_add_param('alphabio', wombat%alphabio, 3.0)

    ! Autotrophy maximum growth rate parameter a [1/s]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('abioa', wombat%abioa, 1.0/86400.0)

    ! Autotrophy maximum growth rate parameter b [1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('bbioa', wombat%bbioa, 1.070)

    ! Heterotrophy maximum growth rate parameter b [1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('bbioh', wombat%bbioh, 1.072)

    ! Phytoplankton half saturation constant for nitrogen uptake [mmolN/m3]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('phykn', wombat%phykn, 2.0)

    ! Phytoplankton half saturation constant for iron uptake [umolFe/m3]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('phykf', wombat%phykf, 1.0)

    ! Phytoplankton half saturation minimum scaler [dimensionless]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('phykminscale', wombat%phykminscale, 0.1)

    ! Phytoplankton allometric exponent for half-saturation coefficient
    !  Wickman et al. (2024) suggests 0.37
    !-----------------------------------------------------------------------
    call g_tracer_add_param('phyallomexp', wombat%phyallomexp, 0.37)

    ! Phytoplankton minimum quota of chlorophyll to carbon [mg/mg]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('phyminqc', wombat%phyminqc, 0.004)

    ! Phytoplankton maximum quota of chlorophyll to carbon [mg/mg]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('phymaxqc', wombat%phymaxqc, 0.030)

    ! Timescale over which chlorophyll to carbon ratios are altered [s]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('phytauqc', wombat%phytauqc, 86400.0)

    ! Phytoplankton optimal quota of iron to carbon [mol/mol]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('phyoptqf', wombat%phyoptqf, 10e-6)

    ! Phytoplankton maximum quota of iron to carbon [mol/mol]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('phymaxqf', wombat%phymaxqf, 50e-6)

    ! Phytoplankton linear mortality rate constant [1/s]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('phylmor', wombat%phylmor, 0.0035/86400.0)

    ! Phytoplankton quadratic mortality rate constant [m3/mmolN/s]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('phyqmor', wombat%phyqmor, 0.05/86400.0)

    ! Phytoplankton biomass threshold to scale recycling & accelerate sinking [mmolC/m3]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('phybiot', wombat%phybiot, 1.0)

    ! Trichodesmium initial slope of P-I curve [mol C (mol Chl)-1 (W m-2)-1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('alphabio_tri', wombat%alphabio_tri, 1.8)

    ! Trichodesmium half saturation constant for iron uptake [µmolFe/m3]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('trikf', wombat%trikf, 0.125)

    ! Trichodesmium typical chlorophyll to carbon ratio [mol Chl (mol C)-1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('trichlc', wombat%trichlc, 0.01)

    ! Trichodesmium typical nitrogen to carbon ratio [mol N (mol C)-1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('trin2c', wombat%trin2c, 50.0/300.0)

    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~!
    !~~~~~~~~~~~~~~~~~~~~~~~~ Zooplankton ~~~~~~~~~~~~~~~~~~~~~~~~!

    ! Zooplankton ingestion efficiency of prey carbon (the rest is egested) [1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('zooCingest', wombat%zooCingest, 0.86)

    ! Zooplankton assimilation of ingested prey carbon (the rest is excreted) [0-1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('zooCassim', wombat%zooCassim, 0.40)

    ! Zooplankton ingestion efficiency of prey carbon (the rest is egested) [1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('zooFeingest', wombat%zooFeingest, 0.20)

    ! Zooplankton assimilation of ingested prey carbon (the rest is excreted) [0-1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('zooFeassim', wombat%zooFeassim, 0.86)

    ! Zooplankton dissolution efficiency of CaCO3 within guts [1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('fgutdiss', wombat%fgutdiss, 0.75)

    ! Zooplankton half saturation coefficient for linear mortality
    !-----------------------------------------------------------------------
    call g_tracer_add_param('zookz', wombat%zookz, 0.25)

    ! Zooplankton reduced grazing efficiency at low oxygen concentrations [mmol O2/m3]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('zooo2efold', wombat%zooo2efold, 10.0)

    ! Zooplankton maximum grazing rate constant [1/s]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('zoogmax', wombat%zoogmax, 3.3/86400.0)

    ! Zooplankton prey capture rate constant for nanophytoplankton [(mmol C m-3)-2 s-1]
    !  - e.g., ciliates feeding on small (nano/pico)phytoplankton
    !  - aim for half-saturation coefficent B1/2 = 2.5 mmolC/m3, where B1/2 = (gmax/eps)^(0.5)
    !-----------------------------------------------------------------------
    call g_tracer_add_param('zooepsphy', wombat%zooepsphy, 0.30/86400.0)

    ! Zooplankton prey capture rate constant for small detritus [(mmol C m-3)-2 s-1]
    !  - e.g., protozoa grazing on slowly sinking detrital particles
    !  - aim for half-saturation coefficent B1/2 = 1.0 mmolC/m3, where B1/2 = (gmax/eps)^(0.5)
    !-----------------------------------------------------------------------
    call g_tracer_add_param('zooepsdet', wombat%zooepsdet, 1.0/86400.0)

    ! Prey switching exponent for microzooplantkon [van Leeuwen et al. (2013), J. Theor. Biol.]
    ! when <1, more even feeding across prey items
    ! when =1, grazing proportional to prey biomasses
    ! when >1, overweighting abundant prey and downweighting scarce prey
    !-----------------------------------------------------------------------
    call g_tracer_add_param('zoopreyswitch', wombat%zoopreyswitch, 1.8)

    ! Zooplankton preference for phytoplankton [0-1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('zprefphy', wombat%zprefphy, 1.0)

    ! Zooplankton preference for detritus [0-1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('zprefdet', wombat%zprefdet, 1.0)

    ! Zooplankton respiration rate constant [1/s]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('zoolmor', wombat%zoolmor, 0.0010/86400.0)

    ! Zooplankton quadratic mortality rate constant [m3/mmolN/s]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('zooqmor', wombat%zooqmor, 0.8/86400.0)

    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~!
    !~~~~~~~~~~~~~~~~~~~~~~~~~~ Detritus ~~~~~~~~~~~~~~~~~~~~~~~~~!

    ! Detritus remineralisation rate constant [(mmol C m-3)-1 s-1]
    !-----------------------------------------------------------------------
    ! Given a quadratic density-dependency of remineralisation of organic
    ! matter concentration, with a detqrem equal to 10-5 per second,
    ! a 50% fraction (f) would be remineralised in 11 days.
    ! -ln(f) / k, where k = reminr*[det]**2
    call g_tracer_add_param('detqrem', wombat%detqrem, 0.3/86400.0)

    ! Base detritus sinking rate coefficient [m/s]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('wdetbio', wombat%wdetbio, 15.0/86400.0)

    ! Detritus maximum sinking rate coefficient [m/s]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('wdetmax', wombat%wdetmax, 42.0/86400.0)

    ! Detritus sinking rate allometric exponent dependence on phytoplankton biomass [1]
    ! - Note that this should always be < 1.0
    !-----------------------------------------------------------------------
    call g_tracer_add_param('wdetphyexp', wombat%wdetphyexp, 0.21)

    ! Detritus sinking rate acceleration due to ballasting of CaCO3 [m/s]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('wdetballast', wombat%wdetballast, 10.0/86400.0)

    ! Depth at which detrital sinking rate reaches its maximum [m]
    ! - We set this to +inf to disable the depth-dependence of detrital sinking
    !-----------------------------------------------------------------------
    call g_tracer_add_param('wdetzscale', wombat%wdetzscale, 1.0E20)

    ! Base CaCO3 sinking rate coefficient [m/s]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('wcaco3', wombat%wcaco3, 7.5/86400.0)

    ! CaCO3 remineralisation rate constant [1/s]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('caco3lrem', wombat%caco3lrem, 0.01/86400.0)

    ! CaCO3 inorganic fraction [1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('f_inorg', wombat%f_inorg, 0.045)

    ! Maximum fraction of PIC to POC during production of CaCO3 [molC/molC]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('pic2pocmax', wombat%pic2pocmax, 0.3)

    ! CaCO3 dissolution factor due to calcite undersaturation (s-1)
    !-----------------------------------------------------------------------
    call g_tracer_add_param('disscal', wombat%disscal, 0.100/86400.0)

    ! CaCO3 dissolution factor due to aragonite undersaturation (s-1)
    !-----------------------------------------------------------------------
    call g_tracer_add_param('dissara', wombat%dissara, 0.100/86400)

    ! CaCO3 dissolution factor due to detritus remineralisation creating
    ! anoxic microenvironment (mol C in CaCO3 (mol C)-1)
    !-----------------------------------------------------------------------
    call g_tracer_add_param('dissdet', wombat%dissdet, 0.200)

    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~!
    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~ Iron ~~~~~~~~~~~~~~~~~~~~~~~~~~~!

    ! Background concentration of weak iron-binding ligand [umol/m3]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('ligW', wombat%ligW, 1.7)

    ! Background concentration of strong iron-binding ligand [umol/m3]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('ligS', wombat%ligS, 0.4)

    ! Set floor for dissolved iron concentration based on the measurement detection limit [umol/m3]
    ! Worsford et al., 2014 Mar. Chem. says anywhere between 10 - 50 pM
    !-----------------------------------------------------------------------
    call g_tracer_add_param('dfefloor', wombat%dfefloor, 0.05)

    ! Scavenging of Fe` onto biogenic particles [(mmol/m3)-1 s-1]
    !-----------------------------------------------------------------------
    ! Ye et al., 2011 (Biogeosciences) find scavenging rates of 30 - 750
    ! (kg/m3)-1 day-1 in mesocosm experiments. Assuming that there are
    ! 40,000 mmol C kg-1 (1 kg of pure carbon contains 83 mol and assuming
    ! that half of marine organic particles are pure carbon by mass means
    ! that roughly 40,000 mmol C kg-1), this translates to scavenging rates
    ! of 0.001 to 0.02 (mmol mass particles / m3)-1 day-1.
    ! NOTE that scavenging becomes less important when colloids dominate.
    call g_tracer_add_param('kscav_dfe', wombat%kscav_dfe, 0.01/86400.0)

    ! Coagulation of dFe onto organic particles [(mmolC/m3)-1 s-1]
    !-----------------------------------------------------------------------
    ! Colloigal coagulation rates are the principal way to remove dFe at high
    ! concentrations. Effectively, when `do_colloidal_shunt == .true.`, the
    ! `kcoag_dfe` parameter sets the maximum dFe concentration via:
    !    [colloidal dFe remaining at equilibrium] = dFe_sources / coagulation_rate
    !  At typical conditions of the deep ocean, colloidal dFe will be:
    !  [colloidal dFe] = 2.18 nM at kcoag_dfe = 1e-8 / 86400.0
    !  [colloidal dFe] = 0.21 nM at kcoag_dfe = 1e-7 / 86400.0
    !  [colloidal dFe] = 0.021 nM at kcoag_dfe = 1e-6 / 86400.0
    call g_tracer_add_param('kcoag_dfe', wombat%kcoag_dfe, 1.0e-7/86400.0)

    ! Rate of aggregation of colloidal iron into authigenic Fe particles [s-1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('kagg_col', wombat%kagg_col, 0.1/86400.0)

    ! Half-saturation coefficient modulating aggregation of colloidal iron [umolFe/m3]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('kagg_kcol', wombat%kagg_kcol, 2.0)

    ! Minimum fraction of dissolved iron apportioned to colloidal iron [1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('fecolminfrac', wombat%fecolminfrac, 0.1)

    ! Base concentration of DOC in the ocean [mmolC/m3]
    call g_tracer_add_param('biodocbase', wombat%biodocbase, 40.0)

    ! Additional concentration of DOC in the ocean scaled against nitrogen limitation [mmolC/m3]
    call g_tracer_add_param('biodocscale', wombat%biodocscale, 40.0)

    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~!
    !~~~~~~~~~~~~~~~~~~~~~~~~~ Sediments ~~~~~~~~~~~~~~~~~~~~~~~~~!

    ! Bottom thickness [m]
    !-----------------------------------------------------------------------
    ! Thickness over which tracer values are integrated to define the bottom layer
    ! - this parameter controls the degree of DIC enrichment within sediment porewaters
    ! - Lower numbers enrich porewaters. We chose 1 m combined with 1.0 detsedimentmax to
    !   achieve a maximum enrichment of 1000 mmol/m3 over bottom DIC concentrations.
    call g_tracer_add_param('bottom_thickness', wombat%bottom_thickness, 1.0)

    ! Detritus remineralisation rate constant in sediments [1/s]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('detlrem_sed', wombat%detlrem_sed, 0.00025/86400.0)

    ! Detrital iron remineralisation rate constant in sediments [1/s]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('detfelrem_sed', wombat%detfelrem_sed, 0.005/86400.0)

    ! CaCO3 remineralization rate constant in sediments [1/s]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('caco3lrem_sed', wombat%caco3lrem_sed, 0.00025/86400.0)

    ! Ceiling of omega in the sediments (controls rate of CaCO3 dissolution) [0-1]
    ! - if == 1.0, then there may be at minimum no dissolution of CaCO3
    ! - if < 1.0, then there is always some dissolution of CaCO3
    ! - at 0.9, 2ºC and caco3lrem_sed = 0.001/86400.0, the e-folding timescale for
    !   dissolution of sedimentary CaCO3 is ~75,000 years.
    ! - at 0.8, 2ºC and caco3lrem_sed = 0.001/86400.0, the e-folding timescale for
    !   dissolution of sedimentary CaCO3 is ~3,300 years.
    !-----------------------------------------------------------------------
    call g_tracer_add_param('omegamax_sed', wombat%omegamax_sed, 0.9)

    ! Exponent for CaCO3 dissolution due to undersaturation in sediments [1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('caco3rem_sedexp', wombat%caco3rem_sedexp, 4.5)

    ! Maximum fraction of detrital carbon that can be present in the active sediment pool [mol/m2]
    ! - This parameter is extremely important for controlling long-term behaviour of deep ocean
    !   carbon, oxygen, nitrate, etc.
    !-----------------------------------------------------------------------
    call g_tracer_add_param('detsedimentmax', wombat%detsedimentmax, 1.0)

    ! Maximum fraction of detrital iron that can be present in the active sediment pool [mol/m2]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('detfesedimentmax', wombat%detfesedimentmax, 100.0e-6)

    ! Set floor on the detrital iron sediment reservoir [umol/m2] in shallow (<=200m) columns.
    ! This replaces the previous approach (taken from WOMBAT legacy) of setting the bottom cell
    ! dFe concentration to 1 nM, which led to sharp gradients and associated issues.
    call g_tracer_add_param('detfesedfloor', wombat%detfesedfloor, 60.0)

    ! Maximum fraction of detrital carbon that can be present in the active sediment pool [mol/m2]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('caco3sedimentmax', wombat%caco3sedimentmax, 2.0)

    ! Set minimum fraction of detrital carbon that is buried in the sediments.
    ! Recommend between 0.01 and 0.2 to prevent unrealistic accumulation in sediments.
    call g_tracer_add_param('fburymin', wombat%fburymin, 0.05)

    ! Set scaler on the fraction of detrital carbon that is buried in the sediments.
    ! Dunne et al., 2007 set this at 0.53, but we set at 0.7 to reduce accumulation.
    call g_tracer_add_param('fburyscaler', wombat%fburyscaler, 0.70)

    ! Set the half-saturation constant for the burial of detrital carbon.
    ! This parameter controls the sensitivity of the burial rate to the organic carbon concentration.
    call g_tracer_add_param('fburykflux', wombat%fburykflux, 5.0)

    ! Set minimum fraction of detrital iron that is buried in the sediments.
    ! Recommend between 0.40 and 0.60 to prevent unrealistic accumulation or depletion.
    call g_tracer_add_param('ffeburymin', wombat%ffeburymin, 0.50)

    ! Set maximum fraction of detrital iron that is buried in the sediments.
    ! Recommend between 0.70 and 0.90 to prevent unrealistic accumulation or depletion.
    call g_tracer_add_param('ffeburymax', wombat%ffeburymax, 0.90)

    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~!
    !~~~~~~~~~~~~~~~~~~~~~~~~~~~ Other ~~~~~~~~~~~~~~~~~~~~~~~~~~~!

    ! Nested timestep for the ecosystem model [s]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('dt_npzd', wombat%dt_npzd, 900.)

    ! Global average surface salinity used for virtual flux correction [g/kg]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('sal_global', wombat%sal_global, 34.6)

    ! Global average surface dic used for virtual flux correction [mol/kg]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('dic_global', wombat%dic_global, 1.90e-3)

    ! Global average surface alk used for virtual flux correction [mol/kg]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('alk_global', wombat%alk_global, 2.225e-3)

    ! Global average surface no3 used for virtual flux correction [mol/kg]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('no3_global', wombat%no3_global, 4.512e-06)

    call g_tracer_end_param_list(package_name)

  end subroutine user_add_params

  !#######################################################################
  !
  ! This is an internal sub, not a public interface.
  ! Add all the tracers to be used in this module.
  !
  subroutine user_add_tracers(tracer_list)
    type(g_tracer_type), pointer, intent(in) :: tracer_list

    character(len=fm_string_len), parameter :: sub_name = 'user_add_tracers'
    real                                    :: as_coeff_wombatlite

    !=======================================================================
    ! Parameters
    !=======================================================================
    ! Add here only the parameters that are required at the time of registeration
    ! (to make flux exchanging ocean tracers known for all PE's)

    ! Air-sea gas exchange coefficient presented in OCMIP2 protocol.
    !-----------------------------------------------------------------------
    ! From Wanninkhof 1992 for steady wind speed (in m/s)
    as_coeff_wombatlite = 0.31 / 3.6e5

    call g_tracer_start_param_list(package_name)

    call g_tracer_add_param('ice_restart_file', wombat%ice_restart_file, 'ice_wombatlite.res.nc')
    call g_tracer_add_param('ocean_restart_file', wombat%ocean_restart_file, 'ocean_wombatlite.res.nc')
    call g_tracer_add_param('IC_file', wombat%IC_file, '')

    call g_tracer_end_param_list(package_name)

    ! Set Restart files
    call g_tracer_set_files(ice_restart_file = wombat%ice_restart_file, &
        ocean_restart_file = wombat%ocean_restart_file )

    !=======================================================================
    ! Specify all tracers of this module
    !=======================================================================
    !
    ! User adds one call for each tracer below!
    ! User should specify if fluxes must be extracted from boundary by passing
    ! one or more of the following methods as .true. and provide the corresponding
    ! parameters array methods: flux_gas, flux_runoff, flux_wetdep, flux_drydep.
    ! Pass an init_value arg if the tracers should be initialized to a nonzero
    ! value everywhere otherwise they will be initialized to zero.
    !
    ! dts: diagnostic (prog = .false.) tracers added here are automatically
    ! registered for restart but not for horizontal advection and diffusion. All
    ! tracer fields are registered for diag output.

    !=======================================================================
    ! Prognostic Tracers
    !=======================================================================

    ! Nitrate
    !-----------------------------------------------------------------------
    ! dts: There is currently no sea-ice coupling of Nitrate
    call g_tracer_add(tracer_list, package_name, &
        name = 'no3', &
        longname = 'Nitrate', &
        units = 'mol/kg', &
        prog = .true., &
        flux_runoff = .true., &
        flux_param  = [ 1.0 ], & ! dts: trunoff supplied in mol/kg
        flux_bottom = .true., &
        flux_virtual = .true.)

    ! Phytoplankton
    !-----------------------------------------------------------------------
    ! dts: There is currently no sea-ice coupling of Phytoplankton
    call g_tracer_add(tracer_list, package_name, &
        name = 'phy', &
        longname = 'Phytoplankton', &
        units = 'mol/kg', &
        prog = .true.)

    ! Phytoplankton Chlorophyll
    !-----------------------------------------------------------------------
    ! dts: There is currently no sea-ice coupling of Phytoplankton
    call g_tracer_add(tracer_list, package_name, &
        name = 'pchl', &
        longname = 'Phytoplankton chlorophyll', &
        units = 'mol/kg', &
        prog = .true.)

    ! Phytoplankton Iron content
    !-----------------------------------------------------------------------
    ! dts: There is currently no sea-ice coupling of Phytoplankton
    call g_tracer_add(tracer_list, package_name, &
        name = 'phyfe', &
        longname = 'Phytoplankton iron content', &
        units = 'mol/kg', &
        prog = .true.)

    ! Oxygen
    !-----------------------------------------------------------------------
    call g_tracer_add(tracer_list, package_name, &
        name = 'o2', &
        longname = 'Oxygen', &
        units = 'mol/kg', &
        prog = .true., &
        flux_gas = .true.,  &
        flux_bottom = .true., &
        flux_gas_name = 'o2_flux', &
        flux_gas_type = 'air_sea_gas_flux_generic', &
        flux_gas_molwt = WTMO2, &
        flux_gas_param = [ as_coeff_wombatlite, 9.7561e-06 ], & ! dts: param(2) converts Pa -> atm
        flux_gas_restart_file = 'ocean_wombatlite_airsea_flux.res.nc')

    ! Zooplankton
    !-----------------------------------------------------------------------
    call g_tracer_add(tracer_list, package_name, &
        name = 'zoo', &
        longname = 'Zooplankton', &
        units = 'mol/kg', &
        prog = .true.)

    ! Zooplankton iron content
    !-----------------------------------------------------------------------
    call g_tracer_add(tracer_list, package_name, &
        name = 'zoofe', &
        longname = 'Zooplankton iron content', &
        units = 'mol/kg', &
        prog = .true.)

    ! Detritus
    !-----------------------------------------------------------------------
    call g_tracer_add(tracer_list, package_name, &
        name = 'det', &
        longname = 'Detritus', &
        units = 'mol/kg', &
        prog = .true., &
        flux_runoff = .true., &
        flux_param  = [ 1.0 ], & ! dts: trunoff supplied in mol/kg
        move_vertical = .true., &
        btm_reservoir = .true.)

    ! Detrital iron content
    !-----------------------------------------------------------------------
    call g_tracer_add(tracer_list, package_name, &
        name = 'detfe', &
        longname = 'Detrital iron content', &
        units = 'mol/kg', &
        prog = .true., &
        move_vertical = .true., &
        btm_reservoir = .true.)

    ! Detrital reference sinking velocity
    !-----------------------------------------------------------------------
    call g_tracer_add(tracer_list, package_name, &
        name = 'detw', &
        longname = 'Detrital reference sinking velocity', &
        units = 'mol/kg m/s', &
        prog = .true., &
        move_vertical = .true., &
        btm_reservoir = .true.)

    ! CaCO3
    !-----------------------------------------------------------------------
    call g_tracer_add(tracer_list, package_name, &
        name = 'caco3', &
        longname = 'CaCO3', &
        units = 'mol/kg', &
        prog = .true., &
        move_vertical = .true., &
        btm_reservoir = .true.)

    ! DIC (Dissolved inorganic carbon)
    !-----------------------------------------------------------------------
    call g_tracer_add(tracer_list, package_name, &
        name = 'dic', &
        longname = 'Dissolved Inorganic Carbon', &
        units = 'mol/kg', &
        prog = .true., &
        flux_gas = .true., &
        flux_gas_name = 'co2_flux', &
        flux_gas_type = 'air_sea_gas_flux_generic', &
        flux_gas_molwt = WTMCO2, &
        flux_gas_param = [ as_coeff_wombatlite, 9.7561e-06 ], & ! dts: param(2) converts Pa -> atm
        flux_gas_restart_file = 'ocean_wombatlite_airsea_flux.res.nc', &
        flux_runoff = .true., &
        flux_param  = [ 1.0 ], & ! dts: trunoff supplied in mol/kg
        flux_bottom = .true., &
        flux_virtual = .true.)

    ! DICp (preformed Dissolved inorganic carbon)
    ! dts: Note, we use flux_virtual=.true. only to ensure that an stf array is allocated for dicp.
    ! The dicp stf is set to equal the dic stf in update_from_coupler.
    !-----------------------------------------------------------------------
    if (do_tracer_dicp) then
      call g_tracer_add(tracer_list, package_name, &
          name = 'dicp', &
          longname = 'preformed Dissolved Inorganic Carbon', &
          units = 'mol/kg', &
          prog = .true., &
          flux_virtual = .true.)
    endif

    ! DICr (remineralised dissolved inorganic carbon)
    !-----------------------------------------------------------------------
    if (do_tracer_dicr) then
      call g_tracer_add(tracer_list, package_name, &
          name = 'dicr', &
          longname = 'remineralised Dissolved Inorganic Carbon', &
          units = 'mol/kg', &
          prog = .true., &
          flux_bottom = .true.)
    endif

    ! Alk (Total carbonate alkalinity)
    !-----------------------------------------------------------------------
    call g_tracer_add(tracer_list, package_name, &
        name = 'alk', &
        longname = 'Alkalinity', &
        units = 'mol/kg', &
        prog = .true., &
        flux_runoff = .true., &
        flux_param  = [ 1.0 ], & ! dts: trunoff supplied in mol/kg
        flux_bottom = .true., &
        flux_virtual = .true.)

    ! Dissolved Iron
    !-----------------------------------------------------------------------
    call g_tracer_add(tracer_list, package_name, &
        name = 'fe', &
        longname = 'Dissolved Iron', &
        units = 'mol/kg', &
        prog = .true., &
        flux_drydep = .true., &
        flux_param  = [ 1.0 ], & ! dts: fe flux supplied in mol/m2/s
        flux_bottom = .true.)

    !=======================================================================
    ! Diagnostic Tracers
    !=======================================================================

    ! Detritus sitting at base of column as sediment
    !-----------------------------------------------------------------------
    ! dts: included here so included in restart
    call g_tracer_add(tracer_list, package_name, &
        name = 'det_sediment', &
        longname = 'Detritus at base of column as sediment', &
        units = 'mol m-2', &
        prog = .false.)

    ! Detrital irons sitting at base of column as sediment
    !-----------------------------------------------------------------------
    ! dts: included here so included in restart
    call g_tracer_add(tracer_list, package_name, &
        name = 'detfe_sediment', &
        longname = 'Detrital iron at base of column as sediment', &
        units = 'mol m-2', &
        prog = .false.)

    ! CaCO3 sitting at base of column as sediment
    !-----------------------------------------------------------------------
    ! dts: included here so included in restart
    call g_tracer_add(tracer_list, package_name, &
        name  = 'caco3_sediment', &
        longname = 'CaCO3 at base of column as sediment', &
        units = 'mol m-2', &
        prog = .false.)

  end subroutine user_add_tracers

  !#######################################################################
  !
  ! <SUBROUTINE NAME="generic_WOMBATlite_update_from_coupler">
  !  <OVERVIEW>
  !     Modify the values obtained from the coupler if necessary.
  !  </OVERVIEW>
  !
  !  <DESCRIPTION>
  !    Some tracer fields could be modified after values are obtained from
  !    the coupler. This subroutine is the place for specific tracer
  !    manipulations. In WOMBATlite we apply virtual flux corrections due
  !    to salt flux restoring/correction here.
  !  </DESCRIPTION>
  !
  !  <TEMPLATE>
  !   call generic_WOMBATlite_update_from_coupler(tracer_list)
  !  </TEMPLATE>
  !
  !  <IN NAME="tracer_list" TYPE="type(g_tracer_type), pointer">
  !   Pointer to the head of generic tracer list.
  !  </IN>
  !
  !  <IN NAME="ilb,jlb" TYPE="integer">
  !   Lower bounds of x and y extents of input arrays on data domain
  !  </IN>
  !
  !  <IN NAME="salt_flux_added" TYPE="real, dimension(ilb:,jlb:), optional">
  !   Surface salt flux into ocean from restoring or flux adjustment [g/m2/s]
  !  </IN>
  ! </SUBROUTINE>
  !
  subroutine generic_WOMBATlite_update_from_coupler(tracer_list, ilb, jlb, salt_flux_added)
    type(g_tracer_type), pointer, intent(in) :: tracer_list
    integer, intent(in)                      :: ilb, jlb
    real, dimension(ilb:,jlb:), intent(in)   :: salt_flux_added

    integer :: isc, iec, jsc, jec, isd, ied, jsd, jed, nk, ntau

    call g_tracer_get_common(isc, iec, jsc, jec, isd, ied, jsd, jed, nk, ntau)

    ! Account for virtual fluxes due to salt flux restoring/correction
    !-----------------------------------------------------------------------
    call g_tracer_get_pointer(tracer_list, 'no3', 'stf', wombat%p_no3_stf)
    wombat%no3_vstf(:,:) = (wombat%no3_global / wombat%sal_global) * salt_flux_added(:,:) ! [mol/m2/s]
    wombat%p_no3_stf(:,:) = wombat%p_no3_stf(:,:) + wombat%no3_vstf(:,:) ! [mol/m2/s]

    call g_tracer_get_pointer(tracer_list, 'dic', 'stf', wombat%p_dic_stf)
    wombat%dic_vstf(:,:) = (wombat%dic_global / wombat%sal_global) * salt_flux_added(:,:) ! [mol/m2/s]
    wombat%p_dic_stf(:,:) = wombat%p_dic_stf(:,:) + wombat%dic_vstf(:,:) ! [mol/m2/s]

    call g_tracer_get_pointer(tracer_list, 'alk', 'stf', wombat%p_alk_stf)
    wombat%alk_vstf(:,:) = (wombat%alk_global / wombat%sal_global) * salt_flux_added(:,:) ! [mol/m2/s]
    wombat%p_alk_stf(:,:) = wombat%p_alk_stf(:,:) + wombat%alk_vstf(:,:) ! [mol/m2/s]

    if (do_tracer_dicp) then
      ! Set dicp stf equal to dic stf
      call g_tracer_set_values(tracer_list, 'dicp', 'stf', wombat%p_dic_stf, isd, jsd)
    endif

  end subroutine generic_WOMBATlite_update_from_coupler

  !#######################################################################
  !
  ! <SUBROUTINE NAME="generic_WOMBATlite_update_from_bottom">
  !  <OVERVIEW>
  !   Set values of bottom fluxes and reservoirs
  !  </OVERVIEW>
  !
  !  <DESCRIPTION>
  !   Some tracers could have bottom fluxes and reservoirs. This subroutine
  !   is the place for specific tracer manipulations.
  !   In WOMBATlite, remineralization from the sediment tracers (which
  !   requires temperature) is done in update_from_source. Deposition from
  !   sinking is handled here.
  !  </DESCRIPTION>
  !
  !  <TEMPLATE>
  !   call generic_WOMBATlite_update_from_bottom(tracer_list, dt, tau)
  !  </TEMPLATE>
  !
  !  <IN NAME="tracer_list" TYPE="type(g_tracer_type), pointer">
  !   Pointer to the head of generic tracer list.
  !  </IN>
  !
  !  <IN NAME="dt" TYPE="real">
  !   Time step increment
  !  </IN>
  !
  !  <IN NAME="tau" TYPE="integer">
  !   Time step index to be used for %field
  !  </IN>
  ! </SUBROUTINE>
  !
  subroutine generic_WOMBATlite_update_from_bottom(tracer_list, dt, tau, model_time)
    type(g_tracer_type), pointer, intent(in) :: tracer_list
    real, intent(in)                         :: dt
    integer, intent(in)                      :: tau
    type(time_type), intent(in)              :: model_time

    integer                            :: isc, iec, jsc, jec, isd, ied, jsd, jed, nk, ntau, i, j
    real, dimension(:,:,:), pointer    :: grid_tmask
    integer, dimension(:,:), pointer   :: grid_kmt
    real                               :: orgflux, boto2, mmol_m3_to_mol_kg
    real, parameter                    :: epsi = 1.0e-30
    logical                            :: used

    call g_tracer_get_common(isc, iec, jsc, jec, isd, ied, jsd, jed, nk, ntau, &
        grid_tmask=grid_tmask, grid_kmt=grid_kmt)

    ! Unit conversion factor
    mmol_m3_to_mol_kg = 1.e-3 / wombat%Rho_0

    ! Move bottom reservoirs to sediment tracers
    !-----------------------------------------------------------------------
    call g_tracer_get_values(tracer_list, 'det', 'btm_reservoir', wombat%det_btm, isd, jsd)
    call g_tracer_get_values(tracer_list, 'detfe', 'btm_reservoir', wombat%detfe_btm, isd, jsd)
    call g_tracer_get_values(tracer_list, 'detw', 'btm_reservoir', wombat%detw_btm, isd, jsd)
    call g_tracer_get_values(tracer_list, 'caco3', 'btm_reservoir', wombat%caco3_btm, isd, jsd)

    ! Calculate burial of deposited detritus (Dunne et al., 2007) and deposited iron (Dale et al., 2015)
    wombat%fbury(:,:) = 0.0
    wombat%ffebury(:,:) = wombat%ffeburymax ! % iron buried when do_burial == .false. to avoid accumulation
    if (do_burial) then
      do i = isc, iec
        do j = jsc, jec
          if (grid_kmt(i,j) > 0) then
            orgflux = wombat%det_btm(i,j) / dt * 86400.0 * 1e3 ! mmol C m-2 day-1
            wombat%fbury(i,j) = max(0.0, min(1.0, wombat%fburymin &
                              + wombat%fburyscaler * (orgflux / (wombat%fburykflux + orgflux))**2.0 ) )  ! Eq. 3 Dunne et al. 2007
            boto2 = wombat%sedo2(i,j) / mmol_m3_to_mol_kg
            wombat%ffebury(i,j) = wombat%ffeburymin + (wombat%ffeburymax - wombat%ffeburymin) &
                                  * (1.0 - tanh(orgflux / max(epsi, boto2))) ! Dale et al., 2015
          endif
        enddo
      enddo
    endif

    call g_tracer_get_pointer(tracer_list, 'det_sediment', 'field', wombat%p_det_sediment)
    wombat%p_det_sediment(:,:,1) = wombat%p_det_sediment(:,:,1) + wombat%det_btm(:,:) * (1.0-wombat%fbury(:,:)) ! [mol/m2]
    call g_tracer_set_values(tracer_list, 'det', 'btm_reservoir', 0.0)

    call g_tracer_get_pointer(tracer_list, 'detfe_sediment', 'field', wombat%p_detfe_sediment)
    wombat%p_detfe_sediment(:,:,1) = wombat%p_detfe_sediment(:,:,1) + wombat%detfe_btm(:,:) * (1.0 - wombat%ffebury(:,:)) ! [mol/m2]
    call g_tracer_set_values(tracer_list, 'detfe', 'btm_reservoir', 0.0)

    call g_tracer_get_pointer(tracer_list, 'caco3_sediment', 'field', wombat%p_caco3_sediment)
    wombat%p_caco3_sediment(:,:,1) =  wombat%p_caco3_sediment(:,:,1) + wombat%caco3_btm(:,:) * (1.0-wombat%fbury(:,:)) ! [mol/m2]
    call g_tracer_set_values(tracer_list, 'caco3', 'btm_reservoir', 0.0)

    ! Set the detrital reference sinking velocity to zero after deposition.
    call g_tracer_set_values(tracer_list, 'detw', 'btm_reservoir', 0.0)

    if (do_burial) then
      ! Recalculate burial rate given fraction burial (fbury) plus whatever exceeds the cap in total sediment detritus
      wombat%det_sed_burial(:,:) = (wombat%det_btm(:,:) * wombat%fbury(:,:) &
                                 + max(0.0, wombat%p_det_sediment(:,:,1) - wombat%detsedimentmax)) / dt
      wombat%detfe_sed_burial(:,:) = (wombat%detfe_btm(:,:) * wombat%ffebury(:,:) &
                                   + max(0.0, wombat%p_detfe_sediment(:,:,1) - wombat%detfesedimentmax)) / dt
      wombat%caco3_sed_burial(:,:) = (wombat%caco3_btm(:,:) * wombat%fbury(:,:) &
                                   + max(0.0, wombat%p_caco3_sediment(:,:,1) - wombat%caco3sedimentmax)) / dt
      ! Cap (i.e., bury permanently) any organic detritus and CaCO3 greater than a threshold concentration.
      ! This avoids an unrealistic accumulation of material that exchanges with the overlying water column.
      wombat%p_det_sediment(:,:,1) = min(wombat%p_det_sediment(:,:,1), wombat%detsedimentmax)
      wombat%p_detfe_sediment(:,:,1) = min(wombat%p_detfe_sediment(:,:,1), wombat%detfesedimentmax)
      wombat%p_caco3_sediment(:,:,1) = min(wombat%p_caco3_sediment(:,:,1), wombat%caco3sedimentmax)
    else
      wombat%det_sed_burial(:,:) = 0.0
      wombat%detfe_sed_burial(:,:) = wombat%detfe_btm(:,:) * wombat%ffebury(:,:) / dt
      wombat%caco3_sed_burial(:,:) = 0.0
    endif



    ! Send diagnostics
    !-----------------------------------------------------------------------
    if (wombat%id_det_sed_depst > 0) &
      used = g_send_data(wombat%id_det_sed_depst, wombat%det_btm / dt, model_time, &
          rmask=grid_tmask(:,:,1), is_in=isc, js_in=jsc, ie_in=iec, je_in=jec)

    if (wombat%id_detfe_sed_depst > 0) &
      used = g_send_data(wombat%id_detfe_sed_depst, wombat%detfe_btm / dt, model_time, &
          rmask=grid_tmask(:,:,1), is_in=isc, js_in=jsc, ie_in=iec, je_in=jec)

    if (wombat%id_caco3_sed_depst > 0) &
      used = g_send_data(wombat%id_caco3_sed_depst, wombat%caco3_btm / dt, model_time, &
          rmask=grid_tmask(:,:,1), is_in=isc, js_in=jsc, ie_in=iec, je_in=jec)

    if (wombat%id_fbury > 0) &
      used = g_send_data(wombat%id_fbury, wombat%fbury, model_time, &
          rmask=grid_tmask(:,:,1), is_in=isc, js_in=jsc, ie_in=iec, je_in=jec)

    if (wombat%id_ffebury > 0) &
      used = g_send_data(wombat%id_ffebury, wombat%ffebury, model_time, &
          rmask=grid_tmask(:,:,1), is_in=isc, js_in=jsc, ie_in=iec, je_in=jec)

    if (wombat%id_det_sed_burial > 0) &
      used = g_send_data(wombat%id_det_sed_burial, wombat%det_sed_burial, model_time, &
          rmask=grid_tmask(:,:,1), is_in=isc, js_in=jsc, ie_in=iec, je_in=jec)

    if (wombat%id_detfe_sed_burial > 0) &
      used = g_send_data(wombat%id_detfe_sed_burial, wombat%detfe_sed_burial, model_time, &
          rmask=grid_tmask(:,:,1), is_in=isc, js_in=jsc, ie_in=iec, je_in=jec)

    if (wombat%id_caco3_sed_burial > 0) &
      used = g_send_data(wombat%id_caco3_sed_burial, wombat%caco3_sed_burial, model_time, &
          rmask=grid_tmask(:,:,1), is_in=isc, js_in=jsc, ie_in=iec, je_in=jec)

  end subroutine generic_WOMBATlite_update_from_bottom

  !#######################################################################
  !
  ! <SUBROUTINE NAME="generic_WOMBATlite_update_from_source">
  !  <OVERVIEW>
  !   Update tracer concentration fields due to the source/sink contributions.
  !  </OVERVIEW>
  !
  !  <DESCRIPTION>
  !   This is the subroutine to contain most of the biogeochemistry for
  !   calculating the interaction of tracers with each other and with outside
  !   forcings.
  !  </DESCRIPTION>
  !
  !  <TEMPLATE>
  !   call generic_WOMBATlite_update_from_source(tracer_list, Temp, Salt, &
  !     dzt, hblt_depth, ilb, jlb, tau, dt, grid_dat, sw_pen, opacity)
  !  </TEMPLATE>
  !
  !  <IN NAME="tracer_list" TYPE="type(g_tracer_type), pointer">
  !   Pointer to the head of generic tracer list.
  !  </IN>
  !
  !  <IN NAME="ilb,jlb" TYPE="integer">
  !   Lower bounds of x and y extents of input arrays on data domain
  !  </IN>
  !
  !  <IN NAME="Temp" TYPE="real, dimension(ilb:,jlb:,:)">
  !   Ocean temperature
  !  </IN>
  !
  !  <IN NAME="Salt" TYPE="real, dimension(ilb:,jlb:,:)">
  !   Ocean salinity
  !  </IN>
  !
  !  <IN NAME="dzt" TYPE="real, dimension(ilb:,jlb:,:)">
  !   Ocean layer thickness (meters)
  !  </IN>
  !
  !  <IN NAME="opacity" TYPE="real, dimension(ilb:,jlb:,:)">
  !   Ocean opacity
  !  </IN>
  !
  !  <IN NAME="sw_pen" TYPE="real, dimension(ilb:,jlb:)">
  !   Shortwave peneteration
  !  </IN>
  !
  !  <IN NAME="hblt_depth" TYPE="real, dimension(ilb:,jlb:)">
  !   Depth of actively mixing layer
  !  </IN>
  !
  !  <IN NAME="grid_dat" TYPE="real, dimension(ilb:,jlb:)">
  !   Grid area
  !  </IN>
  !
  !  <IN NAME="tau" TYPE="integer">
  !   Time step index of %field
  !  </IN>
  !
  !  <IN NAME="dt" TYPE="real">
  !   Time step increment
  !  </IN>
  !
  ! </SUBROUTINE>
  subroutine generic_WOMBATlite_update_from_source(tracer_list, Temp, Salt,  &
      rho_dzt, dzt, hblt_depth, ilb, jlb, tau, dt, grid_dat, model_time, nbands, &
      max_wavelength_band, sw_pen_band, opacity_band)
    type(g_tracer_type), pointer, intent(in)   :: tracer_list
    real, dimension(ilb:,jlb:,:), intent(in)   :: Temp, Salt, rho_dzt, dzt
    real, dimension(ilb:,jlb:), intent(in)     :: hblt_depth
    integer, intent(in)                        :: ilb, jlb, tau
    real, intent(in)                           :: dt
    real, dimension(ilb:,jlb:), intent(in)     :: grid_dat
    type(time_type), intent(in)                :: model_time
    integer, intent(in)                        :: nbands
    real, dimension(:), intent(in)             :: max_wavelength_band
    real, dimension(:,ilb:,jlb:), intent(in)   :: sw_pen_band
    real, dimension(:,ilb:,jlb:,:), intent(in) :: opacity_band

    integer                                 :: isc, iec, jsc, jec, isd, ied, jsd, jed, nk, ntau, tn
    integer                                 :: i, j, k, n, nz, k_bot
    real, dimension(:,:,:), pointer         :: grid_tmask
    integer, dimension(:,:), pointer        :: grid_kmt
    integer, dimension(:,:), allocatable    :: kmeuph ! deepest level of euphotic zone
    integer, dimension(:,:), allocatable    :: k100 ! deepest level less than 100 m
    real                                    :: mmol_m3_to_mol_kg, umol_m3_to_mol_kg
    integer                                 :: ts_npzd ! number of time steps within NPZD model
    real                                    :: dtsb ! number of seconds per NPZD timestep
    real                                    :: rdtts ! 1 / dt
    real                                    :: now_phy_mu, now_pchl_mu, now_phy_dfeupt
    real                                    :: now_phy_kni, now_phy_kfe
    real                                    :: now_phy_lpar, now_phy_lnit, now_phy_lfer
    real                                    :: now_tri_mumax, now_tri_lpar, now_tri_lfer, now_nitrfix
    real                                    :: now_feIII, now_felig, now_ligK, now_fecol
    real                                    :: now_fescaven, now_fecoag2det
    real                                    :: now_phy_feupreg, now_phy_fedoreg
    real                                    :: now_phygrow, now_phymorl, now_phymorq
    real                                    :: now_zooeps, now_zooprefphy, now_zooprefdet
    real                                    :: now_zoograzphy, now_zoograzdet
    real                                    :: now_zoomorl, now_zoomorq
    real                                    :: now_zooexcrphy, now_zooexcrdet
    real                                    :: now_zooassiphy, now_zooassidet
    real                                    :: now_zooegesphy, now_zooegesdet
    real                                    :: now_reminr, now_detremi, now_detferemi
    real                                    :: now_pic2poc, now_dissratcal, now_dissratara, now_dissratpoc
    real                                    :: now_zoodiss, now_caldiss, now_aradiss, now_pocdiss
    real, dimension(nbands)                 :: sw_pen
    real                                    :: swpar
    real                                    :: g_zoo, wzphy, wzdet, Xzoo, I_Xzoo
    real                                    :: zooegesphyfe, zooegesdetfe
    real                                    :: zooassiphyfe, zooassidetfe
    real                                    :: zooexcrphyfe, zooexcrdetfe
    real                                    :: phy_p, phyfe_p, pchl_p, zoo_p, det_p
    real                                    :: phy_mmolm3, zoo_mmolm3, det_mmolm3, no3_mmolm3
    real                                    :: fe_umolm3, caco3_mmolm3, phyfe_mmolm3, o2_mmolm3
    real                                    :: fbc, zval, zval1, zval2
    real                                    :: P_expl, k_loss
    real                                    :: k_zoodiss
    real                                    :: k_fecoag2det, fecoag2det_offset, k_dfeupt
    real, parameter                         :: epsi = 1.0e-30
    integer                                 :: ichl, iter
    real                                    :: par_phy_mldsum, par_z_mldsum
    real                                    :: chl, ndet, carb, zchl, sqrt_zval, phy_chlc, phy_pisl
    real                                    :: theta_opt
    real, dimension(:,:), allocatable       :: ek_bgr, par_bgr_mid, par_bgr_top
    real, dimension(:), allocatable         :: wsink, wsinkcal
    real, dimension(4,61)                   :: zbgr
    real, dimension(3)                      :: dbgr, cbgr
    real                                    :: ztemk, I_ztemk, fe_sfe, partic
    real                                    :: fesol1, fesol2, fesol3, fesol4, fesol5, hp, fe3sol
    real                                    :: inv1, inv2, fe3, FeL1_mid, FeL2_mid, ligW_K
    real                                    :: biof, biodoc
    real                                    :: phy_Fe2C, zoo_Fe2C, det_Fe2C, wdet_ref, wdet_new
    real                                    :: phy_minqfe, phy_maxqfe
    real                                    :: zoo_slmor, o2lim, no3lim
    real                                    :: hco3, ddic, do2_sink
    real                                    :: dzt_bot, dzt_bot_os
    real, dimension(2)                      :: n_pools, c_pools, fe_pools
    logical                                 :: used

    character(len=fm_string_len), parameter :: sub_name = 'generic_WOMBATlite_update_from_source'
    character(len=256), parameter           :: error_header = &
        '==>Error from ' // trim(mod_name) // '(' // trim(sub_name) // '): '

    call g_tracer_get_common(isc, iec, jsc, jec, isd, ied, jsd, jed, nk, ntau, &
        grid_tmask=grid_tmask, grid_kmt=grid_kmt)

    ! dts: Note, other generic_tracer modules call this zt. However here we
    ! call this zw to be consistent with WOMBAT v3, which uses MOM5 terminology.
    ! zm here is halfway between interfaces
    wombat%zw(:,:,:) = 0.0
    wombat%zm(:,:,:) = 0.0
    do j = jsc,jec; do i = isc,iec
      wombat%zw(i,j,1) = dzt(i,j,1)
      wombat%zm(i,j,1) = 0.5 * dzt(i,j,1)
    enddo; enddo
    do k = 2,nk; do j = jsc,jec ; do i = isc,iec
      wombat%zw(i,j,k) = wombat%zw(i,j,k-1) + dzt(i,j,k)
      wombat%zm(i,j,k) = wombat%zw(i,j,k-1) + 0.5 * dzt(i,j,k)
    enddo; enddo ; enddo

    ! Some unit conversion factors
    mmol_m3_to_mol_kg = 1.e-3 / wombat%Rho_0
    umol_m3_to_mol_kg = 1.e-3 * mmol_m3_to_mol_kg


    !=======================================================================
    ! Attenuation coefficients for blue, green and red light
    !=======================================================================
    ! Chlorophyll      ! Blue attenuation    ! Green attenuation   ! Red attenuation
    zbgr(1, 1) =  0.010; zbgr(2, 1) = 0.01618; zbgr(3, 1) = 0.07464; zbgr(4, 1) = 0.3780
    zbgr(1, 2) =  0.011; zbgr(2, 2) = 0.01654; zbgr(3, 2) = 0.07480; zbgr(4, 2) = 0.37823
    zbgr(1, 3) =  0.013; zbgr(2, 3) = 0.01693; zbgr(3, 3) = 0.07499; zbgr(4, 3) = 0.37840
    zbgr(1, 4) =  0.014; zbgr(2, 4) = 0.01736; zbgr(3, 4) = 0.07518; zbgr(4, 4) = 0.37859
    zbgr(1, 5) =  0.016; zbgr(2, 5) = 0.01782; zbgr(3, 5) = 0.07539; zbgr(4, 5) = 0.37879
    zbgr(1, 6) =  0.018; zbgr(2, 6) = 0.01831; zbgr(3, 6) = 0.07562; zbgr(4, 6) = 0.37900
    zbgr(1, 7) =  0.020; zbgr(2, 7) = 0.01885; zbgr(3, 7) = 0.07586; zbgr(4, 7) = 0.37923
    zbgr(1, 8) =  0.022; zbgr(2, 8) = 0.01943; zbgr(3, 8) = 0.07613; zbgr(4, 8) = 0.37948
    zbgr(1, 9) =  0.025; zbgr(2, 9) = 0.02005; zbgr(3, 9) = 0.07641; zbgr(4, 9) = 0.37976
    zbgr(1,10) =  0.028; zbgr(2,10) = 0.02073; zbgr(3,10) = 0.07672; zbgr(4,10) = 0.38005
    zbgr(1,11) =  0.032; zbgr(2,11) = 0.02146; zbgr(3,11) = 0.07705; zbgr(4,11) = 0.38036
    zbgr(1,12) =  0.035; zbgr(2,12) = 0.02224; zbgr(3,12) = 0.07741; zbgr(4,12) = 0.38070
    zbgr(1,13) =  0.040; zbgr(2,13) = 0.02310; zbgr(3,13) = 0.07780; zbgr(4,13) = 0.38107
    zbgr(1,14) =  0.045; zbgr(2,14) = 0.02402; zbgr(3,14) = 0.07821; zbgr(4,14) = 0.38146
    zbgr(1,15) =  0.050; zbgr(2,15) = 0.02501; zbgr(3,15) = 0.07866; zbgr(4,15) = 0.38189
    zbgr(1,16) =  0.056; zbgr(2,16) = 0.02608; zbgr(3,16) = 0.07914; zbgr(4,16) = 0.38235
    zbgr(1,17) =  0.063; zbgr(2,17) = 0.02724; zbgr(3,17) = 0.07967; zbgr(4,17) = 0.38285
    zbgr(1,18) =  0.071; zbgr(2,18) = 0.02849; zbgr(3,18) = 0.08023; zbgr(4,18) = 0.38338
    zbgr(1,19) =  0.079; zbgr(2,19) = 0.02984; zbgr(3,19) = 0.08083; zbgr(4,19) = 0.38396
    zbgr(1,20) =  0.089; zbgr(2,20) = 0.03131; zbgr(3,20) = 0.08149; zbgr(4,20) = 0.38458
    zbgr(1,21) =  0.100; zbgr(2,21) = 0.03288; zbgr(3,21) = 0.08219; zbgr(4,21) = 0.38526
    zbgr(1,22) =  0.112; zbgr(2,22) = 0.03459; zbgr(3,22) = 0.08295; zbgr(4,22) = 0.38598
    zbgr(1,23) =  0.126; zbgr(2,23) = 0.03643; zbgr(3,23) = 0.08377; zbgr(4,23) = 0.38676
    zbgr(1,24) =  0.141; zbgr(2,24) = 0.03842; zbgr(3,24) = 0.08466; zbgr(4,24) = 0.38761
    zbgr(1,25) =  0.158; zbgr(2,25) = 0.04057; zbgr(3,25) = 0.08561; zbgr(4,25) = 0.38852
    zbgr(1,26) =  0.178; zbgr(2,26) = 0.04289; zbgr(3,26) = 0.08664; zbgr(4,26) = 0.38950
    zbgr(1,27) =  0.200; zbgr(2,27) = 0.04540; zbgr(3,27) = 0.08775; zbgr(4,27) = 0.39056
    zbgr(1,28) =  0.224; zbgr(2,28) = 0.04811; zbgr(3,28) = 0.08894; zbgr(4,28) = 0.39171
    zbgr(1,29) =  0.251; zbgr(2,29) = 0.05103; zbgr(3,29) = 0.09023; zbgr(4,29) = 0.39294
    zbgr(1,30) =  0.282; zbgr(2,30) = 0.05420; zbgr(3,30) = 0.09162; zbgr(4,30) = 0.39428
    zbgr(1,31) =  0.316; zbgr(2,31) = 0.05761; zbgr(3,31) = 0.09312; zbgr(4,31) = 0.39572
    zbgr(1,32) =  0.355; zbgr(2,32) = 0.06130; zbgr(3,32) = 0.09474; zbgr(4,32) = 0.39727
    zbgr(1,33) =  0.398; zbgr(2,33) = 0.06529; zbgr(3,33) = 0.09649; zbgr(4,33) = 0.39894
    zbgr(1,34) =  0.447; zbgr(2,34) = 0.06959; zbgr(3,34) = 0.09837; zbgr(4,34) = 0.40075
    zbgr(1,35) =  0.501; zbgr(2,35) = 0.07424; zbgr(3,35) = 0.10040; zbgr(4,35) = 0.40270
    zbgr(1,36) =  0.562; zbgr(2,36) = 0.07927; zbgr(3,36) = 0.10259; zbgr(4,36) = 0.40480
    zbgr(1,37) =  0.631; zbgr(2,37) = 0.08470; zbgr(3,37) = 0.10495; zbgr(4,37) = 0.40707
    zbgr(1,38) =  0.708; zbgr(2,38) = 0.09056; zbgr(3,38) = 0.10749; zbgr(4,38) = 0.40952
    zbgr(1,39) =  0.794; zbgr(2,39) = 0.09690; zbgr(3,39) = 0.11024; zbgr(4,39) = 0.41216
    zbgr(1,40) =  0.891; zbgr(2,40) = 0.10374; zbgr(3,40) = 0.11320; zbgr(4,40) = 0.41502
    zbgr(1,41) =  1.000; zbgr(2,41) = 0.11114; zbgr(3,41) = 0.11639; zbgr(4,41) = 0.41809
    zbgr(1,42) =  1.122; zbgr(2,42) = 0.11912; zbgr(3,42) = 0.11984; zbgr(4,42) = 0.42142
    zbgr(1,43) =  1.259; zbgr(2,43) = 0.12775; zbgr(3,43) = 0.12356; zbgr(4,43) = 0.42500
    zbgr(1,44) =  1.413; zbgr(2,44) = 0.13707; zbgr(3,44) = 0.12757; zbgr(4,44) = 0.42887
    zbgr(1,45) =  1.585; zbgr(2,45) = 0.14715; zbgr(3,45) = 0.13189; zbgr(4,45) = 0.43304
    zbgr(1,46) =  1.778; zbgr(2,46) = 0.15803; zbgr(3,46) = 0.13655; zbgr(4,46) = 0.43754
    zbgr(1,47) =  1.995; zbgr(2,47) = 0.16978; zbgr(3,47) = 0.14158; zbgr(4,47) = 0.44240
    zbgr(1,48) =  2.239; zbgr(2,48) = 0.18248; zbgr(3,48) = 0.14701; zbgr(4,48) = 0.44765
    zbgr(1,49) =  2.512; zbgr(2,49) = 0.19620; zbgr(3,49) = 0.15286; zbgr(4,49) = 0.45331
    zbgr(1,50) =  2.818; zbgr(2,50) = 0.21102; zbgr(3,50) = 0.15918; zbgr(4,50) = 0.45942
    zbgr(1,51) =  3.162; zbgr(2,51) = 0.22703; zbgr(3,51) = 0.16599; zbgr(4,51) = 0.46601
    zbgr(1,52) =  3.548; zbgr(2,52) = 0.24433; zbgr(3,52) = 0.17334; zbgr(4,52) = 0.47313
    zbgr(1,53) =  3.981; zbgr(2,53) = 0.26301; zbgr(3,53) = 0.18126; zbgr(4,53) = 0.48080
    zbgr(1,54) =  4.467; zbgr(2,54) = 0.28320; zbgr(3,54) = 0.18981; zbgr(4,54) = 0.48909
    zbgr(1,55) =  5.012; zbgr(2,55) = 0.30502; zbgr(3,55) = 0.19903; zbgr(4,55) = 0.49803
    zbgr(1,56) =  5.623; zbgr(2,56) = 0.32858; zbgr(3,56) = 0.20898; zbgr(4,56) = 0.50768
    zbgr(1,57) =  6.310; zbgr(2,57) = 0.35404; zbgr(3,57) = 0.21971; zbgr(4,57) = 0.51810
    zbgr(1,58) =  7.079; zbgr(2,58) = 0.38154; zbgr(3,58) = 0.23129; zbgr(4,58) = 0.52934
    zbgr(1,59) =  7.943; zbgr(2,59) = 0.41125; zbgr(3,59) = 0.24378; zbgr(4,59) = 0.54147
    zbgr(1,60) =  8.912; zbgr(2,60) = 0.44336; zbgr(3,60) = 0.25725; zbgr(4,60) = 0.55457
    zbgr(1,61) = 10.000; zbgr(2,61) = 0.47804; zbgr(3,61) = 0.27178; zbgr(4,61) = 0.56870

    !===================================================================================
    ! Attenuation coefficients for blue, green and red light due to detritus (m2 / mg N)
    !  Source: Dutkiewicz et al.(2015) Biogeosciences 12, 4447-4481, Fig. 1b
    !          collated into NetCDF file by Mark Baird for EMS model
    !           - csiro_mass_specific_iops_library.nc
    !          assume blue (450-495 nm), green (495-570 nm) and red (620-750 nm)
    !          to create values, we average absorption within these wavelengths
    !===================================================================================
    ! Blue attenuation    ! Green attenuation   ! Red attenuation
    dbgr(1) = 0.01006;    dbgr(2) = 0.009007;   dbgr(3) = 0.007264

    !===================================================================================
    ! Attenuation coefficients for blue, green and red light due to CaCO3 (m2 / kg CaCO3)
    !  Source: Soja-Wozniak et al., 2019 J. Geophys. Res. (Oceans) 124 https://doi.org/10.1029/2019JC014998
    !          collated into NetCDF file by Mark Baird for EMS model
    !           - csiro_mass_specific_iops_library.nc
    !          assume blue (450-495 nm), green (495-570 nm) and red (620-750 nm)
    !          to create values, we average absorption within these wavelengths
    !===================================================================================
    ! Blue attenuation    ! Green attenuation   ! Red attenuation
    cbgr(1) = 1.55641;    cbgr(2) = 3.200139;   cbgr(3) = 20.068027


    !=======================================================================
    ! Surface gas fluxes
    !=======================================================================
    !
    ! Calculate the surface gas fluxes for the next round of exchange. This
    ! is done here to align with other generic_tracer modules (e.g. BLING).
    ! dts: I think this done here in other modules because they calculate
    ! 3D Carbonate ion concentration (co3_ion) here using the FMS_ocmip2_co2calc
    ! routine. The FMS_ocmip2_co2calc routine also calculates co2star, alpha
    ! and pco2surf, so it makes sense to set these values here rather than
    ! recalculating them in set_boundary_values.

    call g_tracer_get_pointer(tracer_list, 'dic', 'field', wombat%p_dic) ! [mol/kg]
    call g_tracer_get_pointer(tracer_list, 'no3', 'field', wombat%p_no3) ! [mol/kg]
    call g_tracer_get_pointer(tracer_list, 'alk', 'field', wombat%p_alk) ! [mol/kg]

    do k = 1,nk !{
     do j = jsc,jec; do i = isc,iec
       wombat%htotallo(i,j) = wombat%htotal_scale_lo * wombat%htotal(i,j,k)
       wombat%htotalhi(i,j) = wombat%htotal_scale_hi * wombat%htotal(i,j,k)
     enddo; enddo

     if (k==1) then !{
       call FMS_ocmip2_co2calc(CO2_dope_vec, grid_tmask(:,:,k), &
           Temp(:,:,k), Salt(:,:,k), &
           max(0.0, wombat%p_dic(:,:,k,tau)), &
           max(0.0, wombat%p_no3(:,:,k,tau) / 16.), &
           wombat%sio2(:,:), &
           max(0.0, wombat%p_alk(:,:,k,tau)), &
           wombat%htotallo(:,:), wombat%htotalhi(:,:), &
           wombat%htotal(:,:,k), &
           co2_calc=trim(co2_calc), &
           zt=wombat%zw(:,:,k), &
           co2star=wombat%co2_csurf(:,:), alpha=wombat%co2_alpha(:,:), co3_ion=wombat%co3(:,:,k), &
           pCO2surf=wombat%pco2_csurf(:,:), omega_arag=wombat%omega_ara(:,:,k), omega_calc=wombat%omega_cal(:,:,k))

       call g_tracer_set_values(tracer_list, 'dic', 'alpha', wombat%co2_alpha, isd, jsd)
       call g_tracer_set_values(tracer_list, 'dic', 'csurf', wombat%co2_csurf, isd, jsd)

       wombat%co2_star(:,:,1) = wombat%co2_csurf(:,:)

     else

       call FMS_ocmip2_co2calc(CO2_dope_vec, grid_tmask(:,:,k), &
           Temp(:,:,k), Salt(:,:,k), &
           max(0.0, wombat%p_dic(:,:,k,tau)), &
           max(0.0, wombat%p_no3(:,:,k,tau) / 16.), &
           wombat%sio2(:,:), &
           max(0.0, wombat%p_alk(:,:,k,tau)), &
           wombat%htotallo(:,:), wombat%htotalhi(:,:), &
           wombat%htotal(:,:,k), &
           co2_calc=trim(co2_calc), zt=wombat%zw(:,:,k), &
           co2star=wombat%co2_star(:,:,k), co3_ion=wombat%co3(:,:,k), &
           omega_arag=wombat%omega_ara(:,:,k), omega_calc=wombat%omega_cal(:,:,k))

     endif !} if k.eq.1
    enddo !} do k = 1,nk

    !=======================================================================
    ! Calculate the source terms
    !=======================================================================

    wombat%radbio(:,:,:) = 0.0
    wombat%radmid(:,:,:) = 0.0
    wombat%radmld(:,:,:) = 0.0
    wombat%npp3d(:,:,:) = 0.0
    wombat%zsp3d(:,:,:) = 0.0
    wombat%phy_mumax(:,:,:) = 0.0
    wombat%phy_mu(:,:,:) = 0.0
    wombat%pchl_mu(:,:,:) = 0.0
    wombat%phy_kni(:,:,:) = 0.0
    wombat%phy_kfe(:,:,:) = 0.0
    wombat%phy_lpar(:,:,:) = 0.0
    wombat%phy_lnit(:,:,:) = 0.0
    wombat%phy_lfer(:,:,:) = 0.0
    wombat%phy_dfeupt(:,:,:) = 0.0
    wombat%feIII(:,:,:) = 0.0
    wombat%ligK(:,:,:) = 0.0
    wombat%felig(:,:,:) = 0.0
    wombat%fecol(:,:,:) = 0.0
    wombat%fescaven(:,:,:) = 0.0
    wombat%fesources(:,:,:) = 0.0
    wombat%fefloorsrc(:,:,:) = 0.0
    wombat%fesinks(:,:,:) = 0.0
    wombat%fecoag2det(:,:,:) = 0.0
    wombat%phy_feupreg(:,:,:) = 0.0
    wombat%phy_fedoreg(:,:,:) = 0.0
    wombat%phygrow(:,:,:) = 0.0
    wombat%phymorl(:,:,:) = 0.0
    wombat%phymorq(:,:,:) = 0.0
    wombat%zooeps(:,:,:) = 0.0
    wombat%zooprefphy(:,:,:) = 0.0
    wombat%zooprefdet(:,:,:) = 0.0
    wombat%zoograzphy(:,:,:) = 0.0
    wombat%zoograzdet(:,:,:) = 0.0
    wombat%zoomorl(:,:,:) = 0.0
    wombat%zoomorq(:,:,:) = 0.0
    wombat%zooexcrphy(:,:,:) = 0.0
    wombat%zooexcrdet(:,:,:) = 0.0
    wombat%zooassiphy(:,:,:) = 0.0
    wombat%zooassidet(:,:,:) = 0.0
    wombat%zooegesphy(:,:,:) = 0.0
    wombat%zooegesdet(:,:,:) = 0.0
    wombat%reminr(:,:,:) = 0.0
    wombat%detremi(:,:,:) = 0.0
    wombat%detferemi(:,:,:) = 0.0
    wombat%pic2poc(:,:,:) = 0.0
    wombat%dissratcal(:,:,:) = 0.0
    wombat%dissratara(:,:,:) = 0.0
    wombat%dissratpoc(:,:,:) = 0.0
    wombat%zoodiss(:,:,:) = 0.0
    wombat%caldiss(:,:,:) = 0.0
    wombat%aradiss(:,:,:) = 0.0
    wombat%pocdiss(:,:,:) = 0.0
    wombat%zeuphot(:,:) = 0.0
    wombat%fbury(:,:) = 0.0
    wombat%ffebury(:,:) = 0.0
    wombat%fdenit(:,:) = 0.0
    wombat%seddep(:,:) = 0.0
    wombat%sedmask(:,:) = 0.0
    wombat%sedtemp(:,:) = 0.0
    wombat%sedsalt(:,:) = 0.0
    wombat%sedno3(:,:) = 0.0
    wombat%sedo2(:,:) = 0.0
    wombat%seddic(:,:) = 0.0
    wombat%sedalk(:,:) = 0.0
    wombat%sedhtotal(:,:) = 0.0
    wombat%sedco3(:,:) = 0.0
    wombat%sedomega_cal(:,:) = 0.0
    if (do_nitrogen_fixation) then
      wombat%tri_mumax(:,:,:) = 0.0
      wombat%tri_lpar(:,:,:) = 0.0
      wombat%tri_lfer(:,:,:) = 0.0
      wombat%nitrfix(:,:,:) = 0.0
    endif

    ! Allocate and initialise some multi-dimensional variables
    allocate(wsink(nk)); wsink(:)=0.0
    allocate(wsinkcal(nk)); wsinkcal(:)=0.0
    allocate(ek_bgr(nk,3)); ek_bgr(:,:)=0.0
    allocate(par_bgr_mid(nk,3)); par_bgr_mid(:,:)=0.0
    allocate(par_bgr_top(nk,3)); par_bgr_top(:,:)=0.0

    ! Set the maximum index for euphotic depth
    ! dts: in WOMBAT v3, kmeuph and k100 are integers but here they are arrays since zw
    ! may vary spatially
    allocate(kmeuph(isc:iec, jsc:jec)); kmeuph(:,:)=1
    allocate(k100(isc:iec, jsc:jec)); k100(:,:)=1
    do j = jsc,jec; do i = isc,iec;
      nz = grid_kmt(i,j)
      do k = 1,nz
        if (wombat%zw(i,j,k) <= 400) kmeuph(i,j)=k
        if (wombat%zw(i,j,k) <= 100) k100(i,j)=k
      enddo
    enddo; enddo

    ! Get the timestep for the ecosystem model
    ts_npzd = max(1, nint(dt / wombat%dt_npzd)) ! number of ecosystem timesteps per model timestep
    rdtts = 1 / dt
    dtsb = dt / float(ts_npzd) ! number of seconds per nested ecosystem timestep

    ! Get the prognostic tracer values
    call g_tracer_get_pointer(tracer_list, 'phy', 'field', wombat%p_phy) ! [mol/kg]
    call g_tracer_get_pointer(tracer_list, 'pchl', 'field', wombat%p_pchl) ! [mol/kg]
    call g_tracer_get_pointer(tracer_list, 'phyfe', 'field', wombat%p_phyfe) ! [mol/kg]
    call g_tracer_get_pointer(tracer_list, 'zoo', 'field', wombat%p_zoo) ! [mol/kg]
    call g_tracer_get_pointer(tracer_list, 'zoofe', 'field', wombat%p_zoofe) ! [mol/kg]
    call g_tracer_get_pointer(tracer_list, 'det', 'field', wombat%p_det) ! [mol/kg]
    call g_tracer_get_pointer(tracer_list, 'detfe', 'field', wombat%p_detfe) ! [mol/kg]
    call g_tracer_get_pointer(tracer_list, 'detw', 'field', wombat%p_detw) ! [mol/kg m/s]
    call g_tracer_get_pointer(tracer_list, 'o2', 'field', wombat%p_o2) ! [mol/kg]
    call g_tracer_get_pointer(tracer_list, 'caco3', 'field', wombat%p_caco3) ! [mol/kg]
    call g_tracer_get_pointer(tracer_list, 'fe', 'field', wombat%p_fe) ! [mol/kg]
    if (do_tracer_dicr) call g_tracer_get_pointer(tracer_list, 'dicr', 'field', wombat%p_dicr) ! [mol/kg]

    !-----------------------------------------------------------------------!
    !-----------------------------------------------------------------------!
    !-----------------------------------------------------------------------!
    !     (\___/)  .-.   .-. .--. .-..-..---.  .--. .-----.                 !
    !     / o o \  : :.-.: :: ,. :: `' :: .; :: .; :`-. .-'                 !
    !    (   "   ) : :: :: :: :: :: .. ::   .':    :  : :                   !
    !     \__ __/  : `' `' ;: :; :: :; :: .; :: :: :  : :                   !
    !               `.,`.,' `.__.':_;:_;:___.':_;:_;  :_;                   !
    !                                                                       !
    ! World Ocean Model of Biogeochemistry And Trophic-dynamics (WOMBAT)    !
    !                                                                       !
    !  Steps:                                                               !
    !    1.  Light attenuation through water column                         !
    !    2.  Nutrient limitation of phytoplankton                           !
    !    3.  Temperature-dependence of heterotrophy                         !
    !    4.  Light limitation of phytoplankton                              !
    !    5.  Realized growth of phytoplankton                               !
    !    6.  Synthesis of chlorophyll                                       !
    !    7.  Phytoplankton uptake of iron                                   !
    !    8.  Iron chemistry                                                 !
    !    9.  Mortality and remineralisation                                 !
    !    10. Zooplankton grazing, egestion, excretion and assimilation      !
    !    11. CaCO3 calculations                                             !
    !    12. Implicit nitrogen fixation                                     !
    !    13. Reference sinking rates for new detritus                       !
    !    14. Tracer tendencies                                              !
    !    15. Check for conservation by ecosystem component                  !
    !    16. Additional operations on tracers                               !
    !    17. Ballasting and pressure effects on sinking                     !
    !    18. Sedimentary processes                                          !
    !                                                                       !
    !-----------------------------------------------------------------------!
    !-----------------------------------------------------------------------!
    !-----------------------------------------------------------------------!


    !-----------------------------------------------------------------------!
    !-----------------------------------------------------------------------!
    !-----------------------------------------------------------------------!
    !  [Step 1] Light attenutation through water column                     !
    !-----------------------------------------------------------------------!
    !-----------------------------------------------------------------------!
    !-----------------------------------------------------------------------!
    do j = jsc,jec; do i = isc,iec
      !--- Retrieve incident light ---!
      ! dts: keep only shortwave wavelengths < 710 nm (taken from COBALT/BLING)
      swpar = 0.0
      do n = 1,nbands;
        if (max_wavelength_band(n) < 710) then
          sw_pen(n) = max(0.0, sw_pen_band(n,i,j))
        else
          sw_pen(n) = 0.0
        endif
        swpar = swpar + sw_pen(n)
      enddo

      !--- Light field ---!

      par_bgr_top(:,:) = 0.0
      par_bgr_mid(:,:) = 0.0

      do k = 1,grid_kmt(i,j)  !{

        ! chlorophyll concentration conversion from mol/kg --> mg/m3 for look-up table
        chl = wombat%p_pchl(i,j,k,tau) * 12.0 / mmol_m3_to_mol_kg
        ! detritus concentration conversion from mol/kg --> mgN/m3 for look-up table
        ndet = max(0.0, wombat%p_det(i,j,k,tau)) * 16.0/122.0 * 14.0 / mmol_m3_to_mol_kg
        ! CaCO3 concentration conversion from mol/kg --> kg/m3 for look-up table
        carb = max(0.0, wombat%p_caco3(i,j,k,tau)) / mmol_m3_to_mol_kg * 100.09 * 1e-3 * 1e-3 ! convert to kg/m3

        ! Attenuation coefficients given chlorophyll concentration
        zchl = max(0.05, min(10.0, chl) )
        ichl = nint( 41 + 20.0*log10(zchl) + epsi )
        ek_bgr(k,1) = ( zbgr(2,ichl) + ndet * dbgr(1) + carb * cbgr(1) ) * dzt(i,j,k)
        ek_bgr(k,2) = ( zbgr(3,ichl) + ndet * dbgr(2) + carb * cbgr(2) ) * dzt(i,j,k)
        ek_bgr(k,3) = ( zbgr(4,ichl) + ndet * dbgr(3) + carb * cbgr(3) ) * dzt(i,j,k)

        ! BGR light available in the water column
        if (swpar>0.0) then
          if (k==1) then
            par_bgr_top(k,1) = swpar * 1.0/3.0  ! Assumes 1/3 of PAR is blue (coming through top of cell)
            par_bgr_top(k,2) = swpar * 1.0/3.0  ! Assumes 1/3 of PAR is green (coming through top of cell)
            par_bgr_top(k,3) = swpar * 1.0/3.0  ! Assumes 1/3 of PAR is red (coming through top of cell)
            par_bgr_mid(k,1) = swpar * 1.0/3.0 * exp(-0.5 * ek_bgr(k,1)) ! Assumes 1/3 of PAR is blue (at centre point)
            par_bgr_mid(k,2) = swpar * 1.0/3.0 * exp(-0.5 * ek_bgr(k,2)) ! Assumes 1/3 of PAR is green (at centre point)
            par_bgr_mid(k,3) = swpar * 1.0/3.0 * exp(-0.5 * ek_bgr(k,3)) ! Assumes 1/3 of PAR is red (at centre point)
          else
            par_bgr_top(k,1) = par_bgr_top(k-1,1) * exp(-ek_bgr(k-1,1))
            par_bgr_top(k,2) = par_bgr_top(k-1,2) * exp(-ek_bgr(k-1,2))
            par_bgr_top(k,3) = par_bgr_top(k-1,3) * exp(-ek_bgr(k-1,3))
            par_bgr_mid(k,1) = par_bgr_mid(k-1,1) * exp(-0.5 * (ek_bgr(k-1,1)+ek_bgr(k,1)))
            par_bgr_mid(k,2) = par_bgr_mid(k-1,2) * exp(-0.5 * (ek_bgr(k-1,2)+ek_bgr(k,2)))
            par_bgr_mid(k,3) = par_bgr_mid(k-1,3) * exp(-0.5 * (ek_bgr(k-1,3)+ek_bgr(k,3)))
          endif
        endif

        ! Light attenuation at mid point of the cells
        wombat%radmid(i,j,k) = par_bgr_mid(k,1) + par_bgr_mid(k,2) + par_bgr_mid(k,3)

      enddo !} k

      ! initialise some variables
      par_phy_mldsum = 0.0
      par_z_mldsum = 0.0
      wombat%zeuphot(i,j) = 0.0  ! Euphotic zone depth set at 0.0 meters when there is no light

      !--- Collect euphotic zone depth, light at mid points, and mean light ---!
      do k = 1,grid_kmt(i,j)  !{

        if (swpar>0.0) then
          ! Euphotic zone
          if (wombat%radmid(i,j,k)>(swpar*0.01) .and. wombat%radmid(i,j,k)>0.01) then
            wombat%zeuphot(i,j) = wombat%zw(i,j,k)
          endif
          ! Light attenuation mean over the grid cells (Eq. 19 of Baird et al., 2020 GMD)
          if (k<grid_kmt(i,j)) then
            wombat%radbio(i,j,k) = ((par_bgr_top(k,1) - par_bgr_top(k+1,1)) / ek_bgr(k,1)) + &
                                   ((par_bgr_top(k,2) - par_bgr_top(k+1,2)) / ek_bgr(k,2)) + &
                                   ((par_bgr_top(k,3) - par_bgr_top(k+1,3)) / ek_bgr(k,3))
          else
            wombat%radbio(i,j,k) = ((par_bgr_top(k,1) - par_bgr_top(k,1)*exp(-ek_bgr(k,1))) / ek_bgr(k,1)) + &
                                   ((par_bgr_top(k,2) - par_bgr_top(k,2)*exp(-ek_bgr(k,2))) / ek_bgr(k,2)) + &
                                   ((par_bgr_top(k,3) - par_bgr_top(k,3)*exp(-ek_bgr(k,3))) / ek_bgr(k,3))
          endif
        else
          wombat%radbio(i,j,k) = 0.0
        endif

        ! Integrated light field in the mixed layer
        if (wombat%zw(i,j,k)<=hblt_depth(i,j)) then
          par_phy_mldsum = par_phy_mldsum + wombat%radbio(i,j,k) * dzt(i,j,k)
          par_z_mldsum = par_z_mldsum + dzt(i,j,k)
        endif

      enddo !}

      !--- Aggregate light in mixed layer and calculate maximum growth rates ---!
      do k = 1,grid_kmt(i,j)  !{

        ! Calculate average light level in the mixed layer
        if (wombat%zw(i,j,k)<=hblt_depth(i,j)) then
          zval = 1.0/(par_z_mldsum + epsi)
          wombat%radmld(i,j,k) = par_phy_mldsum * zval
        else
          wombat%radmld(i,j,k) = wombat%radbio(i,j,k)
        endif

        ! Temperature-dependent maximum growth rate (Eppley curve)
        wombat%phy_mumax(i,j,k) = wombat%abioa * wombat%bbioa ** (Temp(i,j,k)) ! [1/s]

      enddo  !} k

    enddo; enddo

    do tn = 1,ts_npzd  !{

      do k = 1,nk; do j = jsc,jec; do i = isc,iec;

      ! Save unfloored inventories before each biological substep.
      n_pools(1) = wombat%p_no3(i,j,k,tau) + ( wombat%p_phy(i,j,k,tau) + wombat%p_det(i,j,k,tau) &
                 + wombat%p_zoo(i,j,k,tau)) * 16/122.0
      c_pools(1) = wombat%p_dic(i,j,k,tau) + wombat%p_phy(i,j,k,tau) + wombat%p_det(i,j,k,tau) &
                 + wombat%p_zoo(i,j,k,tau) + wombat%p_caco3(i,j,k,tau)
      fe_pools(1) = wombat%p_fe(i,j,k,tau) + wombat%p_phyfe(i,j,k,tau) + wombat%p_detfe(i,j,k,tau) &
                  + wombat%p_zoofe(i,j,k,tau)

      ! Initialise some floored values and ratios (put into nicer units than mol/kg)
      ! Loss/source coefficients are calculated using the floored values but are applied to the
      ! un-floored tracer values
      phy_p = max(0.0, wombat%p_phy(i,j,k,tau))
      phyfe_p = max(0.0, wombat%p_phyfe(i,j,k,tau))
      pchl_p = max(0.0, wombat%p_pchl(i,j,k,tau))
      zoo_p = max(0.0, wombat%p_zoo(i,j,k,tau))
      det_p = max(0.0, wombat%p_det(i,j,k,tau))
      phy_mmolm3 = phy_p / mmol_m3_to_mol_kg ! [mmol/m3]
      phyfe_mmolm3 = phyfe_p / mmol_m3_to_mol_kg ! [mmol/m3]
      zoo_mmolm3 = zoo_p / mmol_m3_to_mol_kg ! [mmol/m3]
      det_mmolm3 = det_p / mmol_m3_to_mol_kg ! [mmol/m3]
      o2_mmolm3 = max(0.0, wombat%p_o2(i,j,k,tau)) / mmol_m3_to_mol_kg ! [mmol/m3]
      no3_mmolm3 = max(0.0, wombat%p_no3(i,j,k,tau)) / mmol_m3_to_mol_kg ! [mmol/m3]
      fe_umolm3 = max(0.0, wombat%p_fe(i,j,k,tau)) / umol_m3_to_mol_kg ![umol/m3]
      caco3_mmolm3 = max(0.0, wombat%p_caco3(i,j,k,tau)) / mmol_m3_to_mol_kg ![mmol/m3]
      ! Only calculate these ratios when the denominator is > 0.0, else 0.0
      if (phy_p > 0.0) then
        phy_chlc = pchl_p / phy_p
        phy_Fe2C = phyfe_p / phy_p
      else
        phy_chlc = 0.0
        phy_Fe2C = 0.0
      endif
      if (zoo_p > 0.0) then
        zoo_Fe2C = max(0.0, wombat%p_zoofe(i,j,k,tau)) / zoo_p
      else
        zoo_Fe2C = 0.0
      endif
      if (det_p > 0.0) then
        det_Fe2C = max(0.0, wombat%p_detfe(i,j,k,tau)) / det_p
        wdet_ref = min(wombat%wdetmax, max(0.0, wombat%p_detw(i,j,k,tau)) / det_p)
      else
        det_Fe2C = 0.0
        wdet_ref = 0.0
      endif


      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !  [Step 2] Nutrient limitation of phytoplankton                        !
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!

      ! 1. Allometric scaling of 0.37 (Wickman et al., 2024; Science)
      ! 2. Apply variable K to set limitation term

      now_phy_kni = wombat%phykn * max(wombat%phykminscale, &
                                             max(0.0, (phy_mmolm3-wombat%phybiot))**(wombat%phyallomexp))
      now_phy_kfe = wombat%phykf * max(wombat%phykminscale, &
                                             max(0.0, (phy_mmolm3-wombat%phybiot))**(wombat%phyallomexp))
      ! Nitrogen limitation (currently Michaelis-Menten term)
      now_phy_lnit = no3_mmolm3 / (no3_mmolm3 + now_phy_kni + epsi)
      ! Iron limitation (Quota model, constants from Flynn & Hipkin 1999)
      phy_minqfe = 0.00167 / 55.85 * max(wombat%phyminqc, phy_chlc)*12 + &
                   1.21e-5 * 14.0 / 55.85 / 7.625 * 0.5 * 1.5 * now_phy_lnit + &
                   1.15e-4 * 14.0 / 55.85 / 7.625 * 0.5 * now_phy_lnit
      now_phy_lfer = min(1.0, max(0.0, (phy_Fe2C - phy_minqfe) / wombat%phyoptqf ))

      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !  [Step 3] Heterotrophy and remineralisation                           !
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!

      ! Temperature dependance of heterotrophy (applies to bact and zoo)
      fbc = wombat%bbioh ** (Temp(i,j,k))

      ! Variable rates of remineralisation
      o2lim = 1.0 - exp(-max(0.0, o2_mmolm3))
      now_reminr = wombat%detqrem * fbc * o2lim


      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !  [Step 4] Light limitation of phytoplankton                           !
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!

      ! 1. Initial slope of Photosynthesis-Irradiance curve
      ! 2. Light limitation

      phy_pisl  = max(phy_chlc, wombat%phyminqc) * wombat%alphabio
      now_phy_lpar = (1. - exp(-phy_pisl * wombat%radbio(i,j,k)))


      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !  [Step 5] Realized growth rate of phytoplankton                       !
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!

      ! 1. Apply light and nutrient limitations to maximum growth rate

      now_phy_mu = wombat%phy_mumax(i,j,k) * now_phy_lpar * &
                             min(now_phy_lnit, now_phy_lfer)

      if (wombat%p_no3(i,j,k,tau) > epsi) then
        now_phygrow = now_phy_mu * phy_p ! [molC/kg/s]
      else
        now_phygrow = 0.0
      endif


      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !  [Step 6] Synthesis of chlorophyll                                    !
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!

      ! 1. Estimate the target Chl:C ratio required to support maximum growth
      !    This is a direct approximation of Geider, MacIntyre & Kana (1997):
      !     - Chl increased in response to low light (we use the mean of the MLD)
      !     - Chl decreased in response to nutrient limitation
      theta_opt = wombat%phymaxqc / (1.0 + &
                  ( wombat%alphabio * wombat%radmld(i,j,k) * wombat%phymaxqc ) &
                 /( epsi + 2.0 * wombat%phy_mumax(i,j,k) * 86400.0 &
                    * max(0.01, min(now_phy_lnit, now_phy_lfer)) ) )

      ! 2. Ensure that a minimum chl:c ratio must be maintained by the cell
      theta_opt = max(wombat%phyminqc, theta_opt)

      ! 3. Estimate the rate that chlorophyll is synthesized towards this optimal
      !    Rates of chlorophyll synthesis are not instantaneous, and take hours to days
      !    Here, we make chlorophyll synthesis respond on a timescale of phytauqc
      now_pchl_mu = now_phy_mu * pchl_p &
                            + (theta_opt - phy_chlc) / wombat%phytauqc * phy_p


      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !  [Step 7] Phytoplankton uptake of iron                                !
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!

      ! 1. Maximum iron content of phytoplankton cell
      ! 2. Ensure that dFe uptake increases or decreases in response to cell quota
      ! 3. Iron uptake of phytoplankton (reduced 10-fold in darkness)

      phy_maxqfe = phy_mmolm3 * wombat%phymaxqf  !mmol Fe / m3
      if (phy_p > epsi) then
        now_phy_feupreg = (4.0 - 4.5 * now_phy_lfer / &
                                    (now_phy_lfer + 0.5) )
        now_phy_fedoreg = max(0.0, (1.0 - phyfe_mmolm3/phy_maxqfe) / &
                                    abs(1.05 - phyfe_mmolm3/phy_maxqfe) )
      else
        now_phy_feupreg = 1.0
        now_phy_fedoreg = 1.0
      endif

      ! wombat%phy_dfeupt is handled semi-implicitly. Calculate the semi-implicit rate
      ! constant to be applied in the application of the tracer tendencies (dissolved Fe
      ! equation). Note, only the numerator of the Monod term is treated implicitly
      k_dfeupt = wombat%phy_mumax(i,j,k) * phy_maxqfe * &
                max(0.01, now_phy_lpar)**0.5 * &
                now_phy_feupreg * now_phy_fedoreg * mmol_m3_to_mol_kg &
                / ((fe_umolm3 + now_phy_kfe) * umol_m3_to_mol_kg)


      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !  [Step 8] Iron chemistry (precipitation, scavenging & coagulation)    !
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!

      ! Estimate solubility of Fe3+ (free Fe) in solution using temperature,
      ! pH and salinity using the equations of Liu & Millero (1999)
      ztemk = max(5.0, Temp(i,j,k)) + 273.15    ! temperature in kelvin
      I_ztemk = 1.0 / ztemk
      zval = 19.924 * Salt(i,j,k) / ( 1000. - 1.005 * Salt(i,j,k))
      sqrt_zval = sqrt(zval)
      fesol1 = 10.0**(-13.486 - 0.1856*sqrt_zval + 0.3073*zval + 5254.0*I_ztemk)
      fesol2 = 10.0**(2.517 - 0.8885*sqrt_zval + 0.2139*zval - 1320.0*I_ztemk)
      fesol3 = 10.0**(0.4511 - 0.3305*sqrt_zval - 1996.0*I_ztemk)
      fesol4 = 10.0**(-0.2965 - 0.7881*sqrt_zval - 4086.0*I_ztemk)
      fesol5 = 10.0**(4.4466 - 0.8505*sqrt_zval - 7980.0*I_ztemk)
      if (wombat%htotal(i,j,k)>0.0) then
        hp = wombat%htotal(i,j,k)
      else
        hp = 1.25893e-08 ! dts: =10.0**(-7.9)
      endif
      fe3sol = fesol1 * ( hp*hp*hp + fesol2*hp*hp + fesol3*hp + fesol4 + fesol5/hp ) *1e9

      ! Estimate total colloidal iron following Tagliabue et al. (2023).
      ! Colloidal dFe is considered to be whatever exceeds the inorganic solubility
      ! ceiling, although there is always a hard lower limit of 10% of total dFe.
      if (do_colloidal_shunt) then
        now_fecol = max(wombat%fecolminfrac * fe_umolm3, fe_umolm3 - fe3sol)
      else
        now_fecol = 0.0
      endif

      ! Determine equilibriuim fractionation of the remaining dFe (non-colloidal)
      ! between Fe' and ligand-bound iron (L-Fe). Below, temperature increases Keq
      ! (reducing free Fe), light decreases Keq (increasing free Fe), pH decreases Keq
      ! and DOC increases Keq. The temperature-dependency comes from Volker & Tagliabue
      ! (2015), while the light dependency is informed by Barbeau et al. (2001) who saw
      ! a 0.7 log10 unit decrease in K in high light. The pH and DOC dependency (3rd term)
      ! comes from Ye et al. (2020) and increases binding strength at lower pH and higher
      ! concentrations of DOC.
      fe_sfe = max(0.0, fe_umolm3 - now_fecol)
      biodoc = wombat%biodocbase + (1.0 - now_phy_lnit) * wombat%biodocscale ! proxy of DOC (mmol/m3)
      now_ligK = 1e-9 * ( 10.0**( (17.27 - 1565.7 * I_ztemk ) &
                                  - 0.7 * wombat%radbio(i,j,k) / (wombat%radbio(i,j,k) + 10.0) ) &
                                  + 10.0**( (-2e-4*biodoc + 0.034)*biodoc  - 1.67*(-log10(hp)) + 24.36 ) )
      ligW_K = now_ligK * 10.0**(-1.5) ! ligand binding constant for weak ligands (assumed to be -1.5 log10 units weaker)
      if (do_two_ligands) then
        ! Newton-Raphson to solve: x + K1*L1*x/(1+K1*x) + K2*L2*x/(1+K2*x) = fe_sfe
        ! Initial guess is the max of two limiting-case approximations:
        !   - low-Fe (ligand-unsaturated, K*x<<1): x ~ fe_sfe / (1 + K1*L1 + K2*L2)
        !   - high-Fe (ligand-saturated, K*x>>1): x ~ fe_sfe - L1 - L2
        ! Both underestimate x*, so max() picks whichever regime applies.
        fe3 = max( fe_sfe / (1.0 + now_ligK*wombat%ligS + ligW_K*wombat%ligW + epsi), &
                    fe_sfe - wombat%ligS - wombat%ligW )
        fe3 = max(0.0, min(fe3, fe_sfe))
        do iter = 1, 8
          inv1 = 1.0 / (1.0 + now_ligK * fe3) ! 1/(1 + K1*x)
          inv2 = 1.0 / (1.0 + ligW_K * fe3)               ! 1/(1 + K2*x)
          FeL1_mid = now_ligK * wombat%ligS * fe3 * inv1
          FeL2_mid = ligW_K * wombat%ligW * fe3 * inv2
          zval = fe3 + FeL1_mid + FeL2_mid - fe_sfe       ! f(x)
          fe3 = fe3 - zval / &                            ! x - f(x)/f'(x)
              (1.0 + now_ligK*wombat%ligS*inv1*inv1 + ligW_K*wombat%ligW*inv2*inv2)
          fe3 = max(0.0, min(fe3, fe_sfe))
        enddo
        now_feIII = fe3
      else
        now_ligK = (now_ligK*wombat%ligS + ligW_K*wombat%ligW) / (wombat%ligS + wombat%ligW)
        zval = 1.0 + (wombat%ligS + wombat%ligW) * now_ligK - fe_sfe * now_ligK
        now_feIII = ( -zval + SQRT( zval*zval + 4.0*now_ligK*fe_sfe ) ) &
                              / ( 2.*now_ligK + epsi )
        now_feIII = max(0.0, min(now_feIII, fe_sfe) )
      endif
      now_felig = max(0.0, fe_sfe - now_feIII)

      ! Scavenging of Fe` onto biogenic particles
      partic = (det_mmolm3*2 + caco3_mmolm3*8.3)
      now_fescaven = now_feIII * (1e-7/86400.0 + wombat%kscav_dfe * partic)

      ! Coagulation of colloidal Fe (umol/m3) to form sinking particles (mmol/m3)
      ! Following Tagliabue et al. (2023), make coagulation rate dependent on DOC and Phytoplankton biomass
      ! wombat%fecoag2det is handled semi-implicitly. Calculate the semi-implicit rate constant
      ! to be applied in the application of the tracer tendencies (dissolved Fe equation).
      biof = max(1/3., phy_mmolm3 / (phy_mmolm3 + 0.03))
      if (wombat%zw(i,j,k)<=hblt_depth(i,j)) then
        zval = (      (12.*biof*biodoc + 9.05*det_mmolm3) &
                + 2.49*det_mmolm3 + 127.8*biof*biodoc + 725.7*det_mmolm3 )*wombat%kcoag_dfe &
               + wombat%kagg_col * now_fecol**4 / (now_fecol**4 + wombat%kagg_kcol**4)
      else
        zval = ( 0.01 * (12.*biof*biodoc + 9.05*det_mmolm3) &
                + 2.49*det_mmolm3 + 127.8*biof*biodoc + 725.7*det_mmolm3 )*wombat%kcoag_dfe &
               + wombat%kagg_col * now_fecol**4 / (now_fecol**4 + wombat%kagg_kcol**4)
      endif
      if (.not. do_colloidal_shunt) then
        k_fecoag2det = 0.0
        fecoag2det_offset = 0.0

      ! Semi-implicit handling of each part of fecol = max(0.1*fe, fe-fe3sol), which is
      ! piecewise-linear in fe
      else if ((1.0 - wombat%fecolminfrac) * fe_umolm3 <= fe3sol) then
        ! fecol = 0.1*fe (floor regime): purely proportional to fe, no offset
        k_fecoag2det = wombat%fecolminfrac * zval
        fecoag2det_offset = 0.0
      else
        ! fecol = fe - fe3sol (excess-over-solubility regime)
        k_fecoag2det = zval
        fecoag2det_offset = zval * fe3sol * umol_m3_to_mol_kg
      endif

      ! Convert the terms back to mol/kg
      now_fescaven = now_fescaven * umol_m3_to_mol_kg
      now_feIII = now_feIII * umol_m3_to_mol_kg
      now_ligK = now_ligK * 1e9 ! PJB: convert back to L/mol
      now_felig = now_felig * umol_m3_to_mol_kg
      now_fecol = now_fecol * umol_m3_to_mol_kg


      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !  [Step 9] Mortality and remineralisation                              !
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!

      ! NOTE: wombat%phymorq, wombat%zoomorq and wombat%detremi are now handled semi-implicitly
      ! and are calculated in the application of the tracer tendencies

      now_phymorl = wombat%phylmor * fbc * phy_p ! [molC/kg/s]

      ! reduce linear mortality (respiration losses) of zooplankton when there is low biomass
      zoo_slmor = zoo_mmolm3 / (zoo_mmolm3 + wombat%zookz)
      now_zoomorl = wombat%zoolmor * fbc * zoo_p * zoo_slmor ! [molC/kg/s]


      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !  [Step 10] Zooplankton grazing, egestion, excretion and assimilation  !
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!

      ! Calculate the prey biomass from dietary fractions (Gentleman et al., 2003)
      if ((wombat%zprefphy + wombat%zprefdet) > 0.0) then
        now_zooprefphy = wombat%zprefphy / (wombat%zprefphy + wombat%zprefdet)
        now_zooprefdet = wombat%zprefdet / (wombat%zprefphy + wombat%zprefdet)
      else
        now_zooprefphy = 0.5
        now_zooprefdet = 0.5
      endif
      ! Gentleman et al. (2003) DSRII
      !   - add a switching component designed to weight the diet towards abundant prey
      !   - see their Eq. 19
      ! Emulates empirical basis of selective feeding on more abundant prey (Kiorboe et al., 2017; L&O)
      wzphy = (now_zooprefphy * phy_mmolm3)**wombat%zoopreyswitch
      wzdet = (now_zooprefdet * det_mmolm3)**wombat%zoopreyswitch
      now_zooprefphy = wzphy / (wzphy + wzdet + epsi)
      now_zooprefdet = wzdet / (wzphy + wzdet + epsi)

      ! Compute sum of prey-specific Type-III terms to obtain grazing rate [1/s]
      !  - this avoids "perfect substitution" of prey types and aligns with reccommendations of Gentleman et al. (2003)
      zval1 = (now_zooprefphy * phy_mmolm3)**2
      zval2 = (now_zooprefdet * det_mmolm3)**2
      Xzoo = (  wombat%zooepsphy * zval1 + wombat%zooepsdet * zval2 )

      ! Oxygen limitation term reducing zooplankton grazing pressure in low-oxygen waters
      o2lim = 1.0 - exp(-max(0.0, o2_mmolm3)/wombat%zooo2efold)

      ! Grazing rate of zooplankton
      g_zoo = wombat%zoogmax * fbc * o2lim * Xzoo / (wombat%zoogmax * fbc + Xzoo)

      ! We follow Le Mezo & Galbraith (2021) L&O - The fecal iron pump: ...
      !  - egestion, assimilation and excretion of carbon and iron by zooplankton are calculated separately
      !  - the idea is to enrich fecal pellets in iron compared to carbon
      !  1. zooplankton ingest C and Fe (the rest is egested)
      !  2. zooplankton assimilate the ingested C and Fe (the rest is excreted)
      if (Xzoo > epsi) then
        I_Xzoo = 1.0 / Xzoo
        ! find "apparent" community epsilon (prey capture rate coefficient)
        now_zooeps = Xzoo / ( zval1 + zval2 )
        now_zoograzphy = g_zoo * zoo_p * ( wombat%zooepsphy * zval1 * I_Xzoo )! [molC/kg/s]
        now_zoograzdet = g_zoo * zoo_p * ( wombat%zooepsdet * zval2 * I_Xzoo ) ! [molC/kg/s]
      else
        now_zooeps = 0.0
        now_zoograzphy = 0.0
        now_zoograzdet = 0.0
      endif
      now_zooegesphy = now_zoograzphy * (1.0-wombat%zooCingest)
      now_zooegesdet = now_zoograzdet * (1.0-wombat%zooCingest)
      now_zooassiphy = now_zoograzphy * wombat%zooCingest*wombat%zooCassim
      now_zooassidet = now_zoograzdet * wombat%zooCingest*wombat%zooCassim
      now_zooexcrphy = now_zoograzphy * wombat%zooCingest*(1.0-wombat%zooCassim)
      now_zooexcrdet = now_zoograzdet * wombat%zooCingest*(1.0-wombat%zooCassim)
      zooegesphyfe = now_zoograzphy * phy_Fe2C * (1.0-wombat%zooFeingest)
      zooegesdetfe = now_zoograzdet * det_Fe2C * (1.0-wombat%zooFeingest)
      zooassiphyfe = now_zoograzphy * phy_Fe2C * wombat%zooFeingest*wombat%zooFeassim
      zooassidetfe = now_zoograzdet * det_Fe2C * wombat%zooFeingest*wombat%zooFeassim
      zooexcrphyfe = now_zoograzphy * phy_Fe2C * wombat%zooFeingest*(1.0-wombat%zooFeassim)
      zooexcrdetfe = now_zoograzdet * det_Fe2C * wombat%zooFeingest*(1.0-wombat%zooFeassim)

      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !  [Step 11] CaCO3 calculations                                          !
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!

      if (do_caco3_dynamics) then
        ! PIC:POC ratio is a function of the substrate:inhibitor ratio, which is the
        !  HCO3- to free H+ ions ratio (mol/umol), following Lehmann & Bach (2024).
        !  We also add a T-dependent function to scale down CaCO3 production in waters colder
        !  than 3 degrees C based off the observation of no E hux growth beneath this (Fielding 2013; L&O)
        hco3 = wombat%p_dic(i,j,k,tau) - wombat%co3(i,j,k) - wombat%co2_star(i,j,k)
        ! Note the min(2.0, ...) in the exponent is just to prevent potential overflow. It does
        ! not affect answers as pic2poc is capped at 0.3
        now_pic2poc = min(wombat%pic2pocmax, (wombat%f_inorg + 10.0**(min(2.0, -3.0 + 4.31e-6 * &
                                                hco3 / max(1.0E-09, wombat%htotal(i,j,k))))) * &
                                             (0.55 + 0.45 * tanh(Temp(i,j,k) - 4.0)) )
        ! The dissolution rate is a function of omegas for calcite and aragonite, as well the
        !  concentration of POC, following Kwon et al., 2024, Science Advances; Table S1, and
        !  we account for the dissolution due to zooplankton grazing on particulates
        now_dissratcal = (wombat%disscal * max(0.0, 1.0 - wombat%omega_cal(i,j,k))**2.2)
        now_dissratara = (wombat%dissara * max(0.0, 1.0 - wombat%omega_ara(i,j,k))**1.5)
        now_dissratpoc = (wombat%dissdet * now_reminr * det_mmolm3**2.0)
      else
        now_pic2poc = wombat%f_inorg + 0.025
        now_dissratcal = wombat%caco3lrem
        now_dissratara = 0.0
        now_dissratpoc = 0.0
      endif

      ! wombat%zoodiss is handled semi-implicitly. Calculate the semi-implicit rate constant to
      ! be applied in the application of the tracer tendencies (CaCO3 equation).
      k_zoodiss = 0.0
      if (det_p > epsi) then
        k_zoodiss = max(0.0, now_zoograzdet * wombat%fgutdiss / det_p)
      endif


      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !  [Step 12] Implicit nitrogen fixation                                 !
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!

      now_tri_mumax = 0.0
      now_tri_lfer = 0.0
      now_tri_lpar = 0.0
      now_nitrfix = 0.0
      if (do_nitrogen_fixation) then
        ! Temperature dependent maximum growth rate of Trichodesmium (Jiang et al., 2018)
        if (Temp(i,j,k)>15.8) then
          now_tri_mumax = max(0.0, ( ( -3.99e-4 * Temp(i,j,k)**3.0 ) + &
                                             (  0.02685 * Temp(i,j,k)**2.0 ) + &
                                             ( -0.555 * Temp(i,j,k) ) + 3.633 )) / 86400.0
        endif
        ! Nutrient and light limitation terms
        now_tri_lfer = max(0.0, min(1.0, fe_umolm3 / (fe_umolm3 + wombat%trikf)))
        now_tri_lpar = max(0.0, min(1.0, (1. - exp(-wombat%alphabio_tri * wombat%trichlc * wombat%radbio(i,j,k)))))
        ! Nitrogen fixation rate of Trichodesmium
        now_nitrfix = now_tri_mumax * (1.0 - now_phy_lnit) &
                                * min(now_tri_lfer, now_tri_lpar) &
                                * wombat%trin2c * 1e-6  ! 1e-6 scaler to account for biomass in mol/kg
      endif


      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !  [Step 13] Reference sinking rates for new detritus                   !
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!

      ! Threshold surface biomass of phytoplankton below which sinking rates are decelerated
      zval1 = max(0.001, wombat%phybiot / (1.0 - wombat%wdetphyexp * 0.5))
      ! Phytoplankton biomass at the surface as proxy for community mean particle size
      zval2 = max(0.0, wombat%p_phy(i,j,1,tau) / mmol_m3_to_mol_kg)
      ! Use broken function for smooth deceleration of sinking rates at low biomass
      if (zval2 < zval1) then
        wdet_new = max(0.0, wombat%wdetbio * (zval1 - wombat%phybiot)**(wombat%wdetphyexp) &
                            * (zval2 / zval1)**2)
      else
        wdet_new = max(0.0, wombat%wdetbio * max(0.0, zval2 - wombat%phybiot)**(wombat%wdetphyexp))
      endif


      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !  [Step 14] Tracer tendencies                                          !
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!

      ! Phytoplankton equation (semi-implicit) ! [molC/kg]
      !-----------------------------------------------------------------------
      P_expl = now_phygrow &
             - now_phymorl &
             - now_zoograzphy
      ! phymorq is quadratic in phy. The non-implicit factor uses the concentration after
      ! applying the explicit tendencies
      zval1 = max(0.0, wombat%p_phy(i,j,k,tau) + dtsb * P_expl)
      zval2 = min(0.0, wombat%p_phy(i,j,k,tau) + dtsb * P_expl)
      k_loss = wombat%phyqmor / mmol_m3_to_mol_kg * zval1
      wombat%p_phy(i,j,k,tau) = zval2 + zval1 / (1.0 + dtsb * k_loss)
      ! Back-calculate phymorq for use below and for diagnostic output
      now_phymorq = k_loss * wombat%p_phy(i,j,k,tau) ! [molC/kg/s]

      ! Phytoplankton chlorophyll equation ! [molChl/kg]
      !-----------------------------------------------------------------------
      wombat%p_pchl(i,j,k,tau) = wombat%p_pchl(i,j,k,tau) + dtsb * ( &
                                 now_pchl_mu &
                               - now_phymorl * phy_chlc &
                               - now_phymorq * phy_chlc &
                               - now_zoograzphy * phy_chlc )

      ! Net primary productivity ! [molC/kg/s]
      wombat%npp3d(i,j,k) = wombat%npp3d(i,j,k) + dtsb * (now_phygrow)

      ! Zooplankton equation (semi-implicit) ! [molC/kg]
      !-----------------------------------------------------------------------
      P_expl = now_zooassiphy &
             + now_zooassidet &
             - now_zoomorl
      ! zoomorq is quadratic in zoo. The non-implicit factor uses the concentration after
      ! applying the explicit tendencies
      zval1 = max(0.0, wombat%p_zoo(i,j,k,tau) + dtsb * P_expl)
      zval2 = min(0.0, wombat%p_zoo(i,j,k,tau) + dtsb * P_expl)
      k_loss = wombat%zooqmor / mmol_m3_to_mol_kg * zval1
      wombat%p_zoo(i,j,k,tau) = zval2 + zval1 / (1.0 + dtsb * k_loss)
      ! Back-calculate zoomorq for use below and diagnostic output
      now_zoomorq = k_loss * wombat%p_zoo(i,j,k,tau) ! [molC/kg/s]

      ! Zooplankton iron equation ! [molFe/kg]
      !-----------------------------------------------------------------------
      wombat%p_zoofe(i,j,k,tau) = wombat%p_zoofe(i,j,k,tau) + dtsb * ( &
                                  zooassiphyfe &
                                + zooassidetfe &
                                - now_zoomorl * zoo_Fe2C &
                                - now_zoomorq * zoo_Fe2C )

      ! Estimate secondary productivity from zooplankton growth ! [molC/kg/s]
      wombat%zsp3d(i,j,k) = wombat%zsp3d(i,j,k) + dtsb * ( &
                            now_zooassiphy &
                          + now_zooassidet )

      ! Detritus equation (semi-implicit) ! [molC/kg]
      !-----------------------------------------------------------------------
      P_expl = now_zooegesphy &
             + now_zooegesdet &
             + now_phymorq &
             + now_zoomorq &
             - now_zoograzdet
      ! detremi is quadratic in det. The non-implicit factor uses the concentration after
      ! applying the explicit tendencies
      zval1 = max(0.0, wombat%p_det(i,j,k,tau) + dtsb * P_expl)
      zval2 = min(0.0, wombat%p_det(i,j,k,tau) + dtsb * P_expl)
      k_loss = now_reminr / mmol_m3_to_mol_kg * zval1
      wombat%p_det(i,j,k,tau) = zval2 + zval1 / (1.0 + dtsb * k_loss)
      ! Back-calculate detremi for use below and diagnostic output
      now_detremi = k_loss * wombat%p_det(i,j,k,tau) ! [molC/kg/s]

      ! Reference sinking rate equation ! [molC//kg m/s]
      !-----------------------------------------------------------------------
      P_expl = ( now_zooegesphy &
               + now_zooegesdet &
               + now_phymorq &
               + now_zoomorq ) * wdet_new &
             -  now_zoograzdet * wdet_ref
      zval1 = max(0.0, wombat%p_detw(i,j,k,tau) + dtsb * P_expl)
      zval2 = min(0.0, wombat%p_detw(i,j,k,tau) + dtsb * P_expl)
      wombat%p_detw(i,j,k,tau) = zval2 + zval1 / (1.0 + dtsb * k_loss)

      ! Detital iron equation ! [molFe/kg] FIRST TREATMENT
      !-----------------------------------------------------------------------
      P_expl = zooegesphyfe &
             + zooegesdetfe &
             + now_phymorq * phy_Fe2C &
             + now_zoomorq * zoo_Fe2C &
             - now_zoograzdet * det_Fe2C
      ! detferemi uses the same specific remineralisation rate as det, preserving the Fe:C ratio.
      zval1 = max(0.0, wombat%p_detfe(i,j,k,tau) + dtsb * P_expl)
      zval2 = min(0.0, wombat%p_detfe(i,j,k,tau) + dtsb * P_expl)
      wombat%p_detfe(i,j,k,tau) = zval2 + zval1 / (1.0 + dtsb * k_loss) ! Use k_loss from det eq above
      ! Back-calculate detferemi for use below and diagnostic output
      now_detferemi = k_loss * max(0.0, wombat%p_detfe(i,j,k,tau)) ! [molFe/kg/s]

      ! Equation for dissolved iron (semi-implicit) ! [molFe/kg]
      !-----------------------------------------------------------------------
      P_expl = now_detferemi &
             + now_zoomorl * zoo_Fe2C &
             + zooexcrphyfe &
             + zooexcrdetfe &
             + now_phymorl * phy_Fe2C &
             - now_fescaven &
             + fecoag2det_offset
      ! Unlike in other semi-implicit equations, fecoag2det and dfeupt use the pre-update fe
      ! concentration for the non-implicit factors, not the concentration after applying the
      ! explicit tendencies.
      k_loss = k_fecoag2det + k_dfeupt
      wombat%p_fe(i,j,k,tau) = (wombat%p_fe(i,j,k,tau) + dtsb * P_expl) / (1.0 + dtsb * k_loss)
      ! Back-calculate fecoag2det and phy_dfeupt for use below and diagnostic output
      now_fecoag2det = k_fecoag2det * wombat%p_fe(i,j,k,tau) - fecoag2det_offset
      now_phy_dfeupt = k_dfeupt * wombat%p_fe(i,j,k,tau)

      ! Detrital iron equation ! [molFe/kg] SECOND TREATMENT
      !-----------------------------------------------------------------------
      wombat%p_detfe(i,j,k,tau) = wombat%p_detfe(i,j,k,tau) + dtsb * ( &
                                  now_fescaven &
                                + now_fecoag2det )

      ! Phytoplankton iron equation ! [molFe/kg]
      !-----------------------------------------------------------------------
      wombat%p_phyfe(i,j,k,tau)  = wombat%p_phyfe(i,j,k,tau) + dtsb * ( &
                                   now_phy_dfeupt &
                                 - now_phymorl * phy_Fe2C &
                                 - now_phymorq * phy_Fe2C &
                                 - now_zoograzphy * phy_Fe2C )

      ! Nitrate equation ! [molN/kg]
      !----------------------------------------------------------------------
      wombat%p_no3(i,j,k,tau) = wombat%p_no3(i,j,k,tau) + dtsb * 16./122. * ( &
                                now_detremi &
                              + now_zoomorl &
                              + now_zooexcrphy &
                              + now_zooexcrdet &
                              + now_phymorl &
                              - now_phygrow )
      if (do_nitrogen_fixation) &
        wombat%p_no3(i,j,k,tau) = wombat%p_no3(i,j,k,tau) + dtsb * now_nitrfix

      ! Oxygen equation ! [molO2/kg]
      !-----------------------------------------------------------------------
      wombat%p_o2(i,j,k,tau) = wombat%p_o2(i,j,k,tau) - 164./122. * dtsb * ( &
                               now_detremi &
                             + now_zoomorl &
                             + now_zooexcrphy &
                             + now_zooexcrdet &
                             + now_phymorl &
                             - now_phygrow )

      ! Equation for CaCO3 (semi-implicit) ! [molCaCO3/kg]
      !-----------------------------------------------------------------------
      P_expl = now_phymorq * now_pic2poc &
             + now_zoomorq * now_pic2poc &
             + now_zoograzphy * (1. - wombat%fgutdiss) * now_pic2poc
      ! zoodiss, caldiss, aradiss and pocdiss are linear in caco3.
      k_loss = now_dissratcal &
             + now_dissratara &
             + now_dissratpoc &
             + k_zoodiss
      zval1 = max(0.0, (wombat%p_caco3(i,j,k,tau) + dtsb * P_expl))
      zval2 = min(0.0, (wombat%p_caco3(i,j,k,tau) + dtsb * P_expl))
      zval = zval1 / (1.0 + dtsb * k_loss)
      wombat%p_caco3(i,j,k,tau) = zval2 + zval
      ! Back-calculate the dissolution terms for use below and diagnostic output
      now_zoodiss = k_zoodiss * zval
      now_caldiss = now_dissratcal * zval
      now_aradiss = now_dissratara * zval
      now_pocdiss = now_dissratpoc * zval

      ! Equation for DIC ! [molC/kg]
      !-----------------------------------------------------------------------
      ddic = now_detremi + now_zoomorl &
           + now_zooexcrphy + now_zooexcrdet &
           + now_phymorl - now_phygrow &
           - now_zoograzphy * (1.0-wombat%fgutdiss) * now_pic2poc &
           - now_phymorq * now_pic2poc &
           - now_zoomorq * now_pic2poc &
           + now_zoodiss + now_caldiss &
           + now_aradiss + now_pocdiss
      wombat%p_dic(i,j,k,tau) = wombat%p_dic(i,j,k,tau) + dtsb * ddic

      ! Equation for DICr ! [molC/kg]
      !-----------------------------------------------------------------------
      if (do_tracer_dicr) wombat%p_dicr(i,j,k,tau) = wombat%p_dicr(i,j,k,tau) + dtsb * ddic

      ! Equation for ALK ! [molC/kg]
      !-----------------------------------------------------------------------
      wombat%p_alk(i,j,k,tau) = wombat%p_alk(i,j,k,tau) + dtsb * 16.0/122.0 * ( &
                                now_phygrow &
                              - now_detremi &
                              - now_zoomorl &
                              - now_zooexcrphy &
                              - now_zooexcrdet &
                              - now_phymorl ) + dtsb * 2.0 * ( &
                                now_zoodiss + now_caldiss &
                              + now_aradiss + now_pocdiss &
                              - now_zoograzphy * (1.0-wombat%fgutdiss) * now_pic2poc &
                              - now_phymorq * now_pic2poc &
                              - now_zoomorq * now_pic2poc )
      if (do_nitrogen_fixation) &
        wombat%p_alk(i,j,k,tau) = wombat%p_alk(i,j,k,tau) - dtsb * now_nitrfix


      wombat%phy_mu(i,j,k) = wombat%phy_mu(i,j,k) + dtsb * now_phy_mu
      wombat%pchl_mu(i,j,k) = wombat%pchl_mu(i,j,k) + dtsb * now_pchl_mu
      wombat%phy_kni(i,j,k) = wombat%phy_kni(i,j,k) + dtsb * now_phy_kni
      wombat%phy_kfe(i,j,k) = wombat%phy_kfe(i,j,k) + dtsb * now_phy_kfe
      wombat%phy_lpar(i,j,k) = wombat%phy_lpar(i,j,k) + dtsb * now_phy_lpar
      wombat%phy_lnit(i,j,k) = wombat%phy_lnit(i,j,k) + dtsb * now_phy_lnit
      wombat%phy_lfer(i,j,k) = wombat%phy_lfer(i,j,k) + dtsb * now_phy_lfer
      wombat%phy_dfeupt(i,j,k) = wombat%phy_dfeupt(i,j,k) + dtsb * now_phy_dfeupt
      wombat%tri_mumax(i,j,k) = wombat%tri_mumax(i,j,k) + dtsb * now_tri_mumax
      wombat%tri_lpar(i,j,k) = wombat%tri_lpar(i,j,k) + dtsb * now_tri_lpar
      wombat%tri_lfer(i,j,k) = wombat%tri_lfer(i,j,k) + dtsb * now_tri_lfer
      wombat%nitrfix(i,j,k) = wombat%nitrfix(i,j,k) + dtsb * now_nitrfix
      wombat%feIII(i,j,k) = wombat%feIII(i,j,k) + dtsb * now_feIII
      wombat%felig(i,j,k) = wombat%felig(i,j,k) + dtsb * now_felig
      wombat%ligK(i,j,k) = wombat%ligK(i,j,k) + dtsb * now_ligK
      wombat%fecol(i,j,k) = wombat%fecol(i,j,k) + dtsb * now_fecol
      wombat%fescaven(i,j,k) = wombat%fescaven(i,j,k) + dtsb * now_fescaven
      wombat%fecoag2det(i,j,k) = wombat%fecoag2det(i,j,k) + dtsb * now_fecoag2det
      wombat%phy_feupreg(i,j,k) = wombat%phy_feupreg(i,j,k) + dtsb * now_phy_feupreg
      wombat%phy_fedoreg(i,j,k) = wombat%phy_fedoreg(i,j,k) + dtsb * now_phy_fedoreg
      wombat%phymorl(i,j,k) = wombat%phymorl(i,j,k) + dtsb * now_phymorl
      wombat%phymorq(i,j,k) = wombat%phymorq(i,j,k) + dtsb * now_phymorq
      wombat%zooeps(i,j,k) = wombat%zooeps(i,j,k) + dtsb * now_zooeps
      wombat%zooprefphy(i,j,k) = wombat%zooprefphy(i,j,k) + dtsb * now_zooprefphy
      wombat%zooprefdet(i,j,k) = wombat%zooprefdet(i,j,k) + dtsb * now_zooprefdet
      wombat%zoograzphy(i,j,k) = wombat%zoograzphy(i,j,k) + dtsb * now_zoograzphy
      wombat%zoograzdet(i,j,k) = wombat%zoograzdet(i,j,k) + dtsb * now_zoograzdet
      wombat%zoomorl(i,j,k) = wombat%zoomorl(i,j,k) + dtsb * now_zoomorl
      wombat%zoomorq(i,j,k) = wombat%zoomorq(i,j,k) + dtsb * now_zoomorq
      wombat%zooexcrphy(i,j,k) = wombat%zooexcrphy(i,j,k) + dtsb * now_zooexcrphy
      wombat%zooexcrdet(i,j,k) = wombat%zooexcrdet(i,j,k) + dtsb * now_zooexcrdet
      wombat%zooassiphy(i,j,k) = wombat%zooassiphy(i,j,k) + dtsb * now_zooassiphy
      wombat%zooassidet(i,j,k) = wombat%zooassidet(i,j,k) + dtsb * now_zooassidet
      wombat%zooegesphy(i,j,k) = wombat%zooegesphy(i,j,k) + dtsb * now_zooegesphy
      wombat%zooegesdet(i,j,k) = wombat%zooegesdet(i,j,k) + dtsb * now_zooegesdet
      wombat%reminr(i,j,k) = wombat%reminr(i,j,k) + dtsb * now_reminr
      wombat%detremi(i,j,k) = wombat%detremi(i,j,k) + dtsb * now_detremi
      wombat%detferemi(i,j,k) = wombat%detferemi(i,j,k) + dtsb * now_detferemi
      wombat%pic2poc(i,j,k) = wombat%pic2poc(i,j,k) + dtsb * now_pic2poc
      wombat%dissratcal(i,j,k) = wombat%dissratcal(i,j,k) + dtsb * now_dissratcal
      wombat%dissratara(i,j,k) = wombat%dissratara(i,j,k) + dtsb * now_dissratara
      wombat%dissratpoc(i,j,k) = wombat%dissratpoc(i,j,k) + dtsb * now_dissratpoc
      wombat%zoodiss(i,j,k) = wombat%zoodiss(i,j,k) + dtsb * now_zoodiss
      wombat%caldiss(i,j,k) = wombat%caldiss(i,j,k) + dtsb * now_caldiss
      wombat%aradiss(i,j,k) = wombat%aradiss(i,j,k) + dtsb * now_aradiss
      wombat%pocdiss(i,j,k) = wombat%pocdiss(i,j,k) + dtsb * now_pocdiss
      ! Collect dFe sources and sinks for diagnostic output
      wombat%fesources(i,j,k) = wombat%fesources(i,j,k) + dtsb * ( &
                              + now_detferemi &
                              + now_zoomorl * zoo_Fe2C &
                              + zooexcrphyfe &
                              + zooexcrdetfe &
                              + now_phymorl * phy_Fe2C)
      wombat%fesinks(i,j,k) = wombat%fesinks(i,j,k) + dtsb * ( &
                            + now_phy_dfeupt &
                            + now_fescaven &
                            + now_fecoag2det)


      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !  [Step 15] Check for conservation of mass by ecosystem component      !
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!

      n_pools(2) = wombat%p_no3(i,j,k,tau) + ( wombat%p_phy(i,j,k,tau) + wombat%p_det(i,j,k,tau) &
                   + wombat%p_zoo(i,j,k,tau) ) * 16/122.0
      c_pools(2) = wombat%p_dic(i,j,k,tau) + wombat%p_phy(i,j,k,tau) + wombat%p_det(i,j,k,tau) &
                 + wombat%p_zoo(i,j,k,tau) + wombat%p_caco3(i,j,k,tau)
      fe_pools(2) = wombat%p_fe(i,j,k,tau) + wombat%p_phyfe(i,j,k,tau) + wombat%p_detfe(i,j,k,tau) &
                  + wombat%p_zoofe(i,j,k,tau)

      if (do_check_n_conserve) then
        if (abs(n_pools(2) - n_pools(1))>1e-16) then
          print *, "--------------------------------------------"
          print *, trim(error_header) // " Ecosystem model is not conserving nitrogen"
          print *, "       Longitude index =", i
          print *, "       Latitude index =", j
          print *, "       Depth index and value =", k, wombat%zm(i,j,k)
          print *, "       Nested timestep number =", tn
          print *, " "
          print *, "       Biological N budget (molN/kg) at two timesteps =", n_pools(1), n_pools(2)
          print *, "       Difference in budget between timesteps =", n_pools(2) - n_pools(1)
          print *, " "
          print *, "       NO3 (molNO3/kg) =", wombat%p_no3(i,j,k,tau)
          print *, "       PHY (molN/kg) =", wombat%p_phy(i,j,k,tau) * 16.0 / 122.0
          print *, "       ZOO (molN/kg) =", wombat%p_zoo(i,j,k,tau) * 16.0 / 122.0
          print *, "       DET (molN/kg) =", wombat%p_det(i,j,k,tau) * 16.0 / 122.0
          print *, " "
          print *, "--------------------------------------------"
          call mpp_error(FATAL, trim(error_header) // " Terminating run due to non-conservation of tracer")
        endif
      endif
      if (do_check_c_conserve) then
        if (abs(c_pools(2) - c_pools(1))>1e-16) then
          print *, "--------------------------------------------"
          print *, trim(error_header) // " Ecosystem model is not conserving carbon"
          print *, "       Longitude index =", i
          print *, "       Latitude index =", j
          print *, "       Depth index and value =", k, wombat%zm(i,j,k)
          print *, "       Nested timestep number =", tn
          print *, " "
          print *, "       Biological C budget (molC/kg) at two timesteps =", c_pools(1), c_pools(2)
          print *, "       Difference in budget between timesteps =", c_pools(2) - c_pools(1)
          print *, " "
          print *, "       DIC (molC/kg) =", wombat%p_dic(i,j,k,tau)
          print *, "       ALK (molC/kg) =", wombat%p_alk(i,j,k,tau)
          print *, "       PHY (molC/kg) =", wombat%p_phy(i,j,k,tau)
          print *, "       ZOO (molC/kg) =", wombat%p_zoo(i,j,k,tau)
          print *, "       DET (molC/kg) =", wombat%p_det(i,j,k,tau)
          print *, "       CaCO3 (molC/kg) =", wombat%p_caco3(i,j,k,tau)
          print *, "       Temp =", Temp(i,j,k)
          print *, "       Salt =", Salt(i,j,k)
          print *, "       surface pCO2 =", wombat%pco2_csurf(i,j)
          print *, "       htotal =", wombat%htotal(i,j,k)
          print *, " "
          print *, "--------------------------------------------"
          call mpp_error(FATAL, trim(error_header) // " Terminating run due to non-conservation of tracer")
        endif
      endif
      if (do_check_fe_conserve) then
        if (abs(fe_pools(2) - fe_pools(1))>1e-16) then
          print *, "--------------------------------------------"
          print *, trim(error_header) // " Ecosystem model is not conserving iron"
          print *, "       Longitude index =", i
          print *, "       Latitude index =", j
          print *, "       Depth index and value =", k, wombat%zm(i,j,k)
          print *, "       Nested timestep number =", tn
          print *, " "
          print *, "       Biological Fe budget (molFe/kg) at two timesteps =", fe_pools(1), fe_pools(2)
          print *, "       Difference in budget between timesteps =", fe_pools(2) - fe_pools(1)
          print *, " "
          print *, "       dFe (molFe/kg) =", wombat%p_fe(i,j,k,tau)
          print *, "       PHYFe (molFe/kg) =", wombat%p_phyfe(i,j,k,tau)
          print *, "       ZOOFe (molFe/kg) =", wombat%p_zoofe(i,j,k,tau)
          print *, "       DETFe (molFe/kg) =", wombat%p_detfe(i,j,k,tau)
          print *, " "
          print *, "--------------------------------------------"
          call mpp_error(FATAL, trim(error_header) // " Terminating run due to non-conservation of tracer")
        endif
      endif

      enddo; enddo; enddo
    enddo !} nested timestep (ts_npzd)

    ! Add biotically induced tendency to biotracers
    !-----------------------------------------------------------------------

    do k = 1,nk; do j = jsc,jec; do i = isc,iec;

      wombat%npp3d(i,j,k) = rdtts * wombat%npp3d(i,j,k) * grid_tmask(i,j,k) ! [mol/kg/s]
      wombat%zsp3d(i,j,k) = rdtts * wombat%zsp3d(i,j,k) * grid_tmask(i,j,k) ! [mol/kg/s]
      wombat%fesources(i,j,k) = rdtts * wombat%fesources(i,j,k) * grid_tmask(i,j,k) ! [mol/kg/s]
      wombat%fesinks(i,j,k) = rdtts * wombat%fesinks(i,j,k) * grid_tmask(i,j,k) ! [mol/kg/s]
      wombat%phy_mu(i,j,k) = rdtts * wombat%phy_mu(i,j,k) * grid_tmask(i,j,k)
      wombat%pchl_mu(i,j,k) = rdtts * wombat%pchl_mu(i,j,k) * grid_tmask(i,j,k)
      wombat%phy_kni(i,j,k) = rdtts * wombat%phy_kni(i,j,k) * grid_tmask(i,j,k)
      wombat%phy_kfe(i,j,k) = rdtts * wombat%phy_kfe(i,j,k) * grid_tmask(i,j,k)
      wombat%phy_lpar(i,j,k) = rdtts * wombat%phy_lpar(i,j,k) * grid_tmask(i,j,k)
      wombat%phy_lnit(i,j,k) = rdtts * wombat%phy_lnit(i,j,k) * grid_tmask(i,j,k)
      wombat%phy_lfer(i,j,k) = rdtts * wombat%phy_lfer(i,j,k) * grid_tmask(i,j,k)
      wombat%phy_dfeupt(i,j,k) = rdtts * wombat%phy_dfeupt(i,j,k) * grid_tmask(i,j,k)
      wombat%tri_mumax(i,j,k) = rdtts * wombat%tri_mumax(i,j,k) * grid_tmask(i,j,k)
      wombat%tri_lpar(i,j,k) = rdtts * wombat%tri_lpar(i,j,k) * grid_tmask(i,j,k)
      wombat%tri_lfer(i,j,k) = rdtts * wombat%tri_lfer(i,j,k) * grid_tmask(i,j,k)
      wombat%nitrfix(i,j,k) = rdtts * wombat%nitrfix(i,j,k) * grid_tmask(i,j,k)
      wombat%feIII(i,j,k) = rdtts * wombat%feIII(i,j,k) * grid_tmask(i,j,k)
      wombat%felig(i,j,k) = rdtts * wombat%felig(i,j,k) * grid_tmask(i,j,k)
      wombat%ligK(i,j,k) = rdtts * wombat%ligK(i,j,k) * grid_tmask(i,j,k)
      wombat%fecol(i,j,k) = rdtts * wombat%fecol(i,j,k) * grid_tmask(i,j,k)
      wombat%fescaven(i,j,k) = rdtts * wombat%fescaven(i,j,k) * grid_tmask(i,j,k)
      wombat%fecoag2det(i,j,k) = rdtts * wombat%fecoag2det(i,j,k) * grid_tmask(i,j,k)
      wombat%phy_feupreg(i,j,k) = rdtts * wombat%phy_feupreg(i,j,k) * grid_tmask(i,j,k)
      wombat%phy_fedoreg(i,j,k) = rdtts * wombat%phy_fedoreg(i,j,k) * grid_tmask(i,j,k)
      wombat%phygrow(i,j,k) = wombat%npp3d(i,j,k)
      wombat%phymorl(i,j,k) = rdtts * wombat%phymorl(i,j,k) * grid_tmask(i,j,k)
      wombat%phymorq(i,j,k) = rdtts * wombat%phymorq(i,j,k) * grid_tmask(i,j,k)
      wombat%zooeps(i,j,k) = rdtts * wombat%zooeps(i,j,k) * grid_tmask(i,j,k)
      wombat%zooprefphy(i,j,k) = rdtts * wombat%zooprefphy(i,j,k) * grid_tmask(i,j,k)
      wombat%zooprefdet(i,j,k) = rdtts * wombat%zooprefdet(i,j,k) * grid_tmask(i,j,k)
      wombat%zoograzphy(i,j,k) = rdtts * wombat%zoograzphy(i,j,k) * grid_tmask(i,j,k)
      wombat%zoograzdet(i,j,k) = rdtts * wombat%zoograzdet(i,j,k) * grid_tmask(i,j,k)
      wombat%zoomorl(i,j,k) = rdtts * wombat%zoomorl(i,j,k) * grid_tmask(i,j,k)
      wombat%zoomorq(i,j,k) = rdtts * wombat%zoomorq(i,j,k) * grid_tmask(i,j,k)
      wombat%zooexcrphy(i,j,k) = rdtts * wombat%zooexcrphy(i,j,k) * grid_tmask(i,j,k)
      wombat%zooexcrdet(i,j,k) = rdtts * wombat%zooexcrdet(i,j,k) * grid_tmask(i,j,k)
      wombat%zooassiphy(i,j,k) = rdtts * wombat%zooassiphy(i,j,k) * grid_tmask(i,j,k)
      wombat%zooassidet(i,j,k) = rdtts * wombat%zooassidet(i,j,k) * grid_tmask(i,j,k)
      wombat%zooegesphy(i,j,k) = rdtts * wombat%zooegesphy(i,j,k) * grid_tmask(i,j,k)
      wombat%zooegesdet(i,j,k) = rdtts * wombat%zooegesdet(i,j,k) * grid_tmask(i,j,k)
      wombat%reminr(i,j,k) = rdtts * wombat%reminr(i,j,k) * grid_tmask(i,j,k)
      wombat%detremi(i,j,k) = rdtts * wombat%detremi(i,j,k) * grid_tmask(i,j,k)
      wombat%detferemi(i,j,k) = rdtts * wombat%detferemi(i,j,k) * grid_tmask(i,j,k)
      wombat%pic2poc(i,j,k) = rdtts * wombat%pic2poc(i,j,k) * grid_tmask(i,j,k)
      wombat%dissratcal(i,j,k) = rdtts * wombat%dissratcal(i,j,k) * grid_tmask(i,j,k)
      wombat%dissratara(i,j,k) = rdtts * wombat%dissratara(i,j,k) * grid_tmask(i,j,k)
      wombat%dissratpoc(i,j,k) = rdtts * wombat%dissratpoc(i,j,k) * grid_tmask(i,j,k)
      wombat%zoodiss(i,j,k) = rdtts * wombat%zoodiss(i,j,k) * grid_tmask(i,j,k)
      wombat%caldiss(i,j,k) = rdtts * wombat%caldiss(i,j,k) * grid_tmask(i,j,k)
      wombat%aradiss(i,j,k) = rdtts * wombat%aradiss(i,j,k) * grid_tmask(i,j,k)
      wombat%pocdiss(i,j,k) = rdtts * wombat%pocdiss(i,j,k) * grid_tmask(i,j,k)

    enddo; enddo; enddo

    !-----------------------------------------------------------------------!
    !-----------------------------------------------------------------------!
    !-----------------------------------------------------------------------!
    !  [Step 16] Additional operations on tracers                           !
    !-----------------------------------------------------------------------!
    !-----------------------------------------------------------------------!
    !-----------------------------------------------------------------------!
    ! Note: shallow (<=200m) columns no longer get a bottom-cell dFe overwrite here. Instead
    ! detfesedfloor is applied to the sediment reservoir (see Step 18).
    do j = jsc,jec; do i = isc,iec;
      if (grid_kmt(i,j) > 0) then
        k = grid_kmt(i,j)
        if (wombat%zw(i,j,k) > 200) then
          do k = 1,nk
            ! pjb: tune minimum dissolved iron concentration to detection limit...
            !       this is essential for ensuring dFe is replenished in upper ocean and actually
            !       looks to be the secret of PISCES ability to replicate dFe limitation in the right places
            ! Only do this where the ocean is > 200m deep to avoid truncating negative tracer concentrations
            ! at river mouths
            wombat%fefloorsrc(i,j,k) = grid_tmask(i,j,k) * rdtts *max(0.0, &
                                       wombat%dfefloor * umol_m3_to_mol_kg - wombat%p_fe(i,j,k,tau))
            wombat%p_fe(i,j,k,tau) = wombat%p_fe(i,j,k,tau) + wombat%fefloorsrc(i,j,k) * dt
          enddo
        endif
      endif
    enddo; enddo

    !-----------------------------------------------------------------------!
    !-----------------------------------------------------------------------!
    !-----------------------------------------------------------------------!
    !  [Step 17] Ballasting and pressure effects on sinking                 !
    !-----------------------------------------------------------------------!
    !-----------------------------------------------------------------------!
    !-----------------------------------------------------------------------!
    !-----------------------------------------------------------------------
    call g_tracer_get_pointer(tracer_list, 'det', 'vmove', wombat%p_wdet) ! [m/s]
    call g_tracer_get_pointer(tracer_list, 'detfe', 'vmove', wombat%p_wdetfe) ! [m/s]
    call g_tracer_get_pointer(tracer_list, 'detw', 'vmove', wombat%p_wdetw) ! [m/s]
    call g_tracer_get_pointer(tracer_list, 'caco3', 'vmove', wombat%p_wcaco3) ! [m/s]

    ! Variable sinking rates of organic detritus (positive for sinking when GOLDtridiag == .true.)
    !                                            (negative for sinking when IOWtridiag ==.true.)
    ! Note: sinking distances are limited in the vertdiff solver to prevent characteristics
    ! crossing within a timestep
    do j = jsc,jec; do i = isc,iec;
      if (grid_kmt(i,j)>0) then
        do k=1,nk
          ! Recover the local reference sinking velocity
          if (wombat%p_det(i,j,k,tau) > 0.0) then
            wdet_ref = min(wombat%wdetmax, max(0.0, wombat%p_detw(i,j,k,tau) / wombat%p_det(i,j,k,tau)))
          else
            wdet_ref = 0.0
          endif
          ! Add ballasting if there is CaCO3 present.
          wsink(k) = wdet_ref + wombat%wdetballast * min(1.0, &
                     (max(0.0, wombat%p_caco3(i,j,k,tau)) / &
                     (max(0.0, wombat%p_det(i,j,k,tau)) + max(0.0, wombat%p_caco3(i,j,k,tau)) + epsi)))
          ! Increase sinking rate with depth to achieve power law behaviour (compression)
          wsink(k) = wsink(k) + max(0.0, min(1.0, wombat%zw(i,j,k)/wombat%wdetzscale) * (wombat%wdetmax - wsink(k)))
          ! CaCO3 sinks slower than general detritus because it tends to be smaller despite high density
          wsinkcal(k) = wsink(k) * wombat%wcaco3/wombat%wdetbio
        enddo
        wombat%p_wdet(i,j,:) = wsink(:)
        wombat%p_wdetfe(i,j,:) = wsink(:)
        wombat%p_wdetw(i,j,:) = wsink(:)
        wombat%p_wcaco3(i,j,:) = wsinkcal(:)
      else
        wombat%p_wdet(i,j,:) = 0.0
        wombat%p_wdetfe(i,j,:) = 0.0
        wombat%p_wdetw(i,j,:) = 0.0
        wombat%p_wcaco3(i,j,:) = 0.0
      endif
    enddo; enddo


    !-----------------------------------------------------------------------!
    !-----------------------------------------------------------------------!
    !-----------------------------------------------------------------------!
    !  [Step 18] Sedimentary processes                                      !
    !-----------------------------------------------------------------------!
    !-----------------------------------------------------------------------!
    !-----------------------------------------------------------------------!
    !-----------------------------------------------------------------------
    !-----------------------------------------------------------------------
    call g_tracer_get_pointer(tracer_list, 'det_sediment', 'field', wombat%p_det_sediment) ! [mol/m2]
    call g_tracer_get_pointer(tracer_list, 'detfe_sediment', 'field', wombat%p_detfe_sediment) ! [mol/m2]
    call g_tracer_get_pointer(tracer_list, 'caco3_sediment', 'field', wombat%p_caco3_sediment) ! [mol/m2]

    ! Ensure adequate detrital Fe supply in shallow waters. This replaces the previous approach
    ! (taken from WOMBAT legacy) of setting the bottom cell dFe concentration to 1 nM.
    do j = jsc,jec; do i = isc,iec;
      if (grid_kmt(i,j) > 0) then
        k = grid_kmt(i,j)
        if (wombat%zw(i,j,k) <= 200) then
          wombat%p_detfe_sediment(i,j,1) = max(wombat%detfesedfloor * 1.0e-6, wombat%p_detfe_sediment(i,j,1))
        endif
      endif
    enddo; enddo

    ! Get bottom conditions, including those that influence bottom fluxes. Bottom conditions are
    ! calculated over a layer defined by wombat%bottom_thickness (default 1 m). This is done because
    ! the bottom layers in MOM6 are usually "vanished" layers. This approach is based on what is done
    ! in COBALT v3.
    do j = jsc,jec; do i = isc,iec;
      if (grid_kmt(i,j)>0) then
        k_bot = 0
        dzt_bot = 0.0
        do k = grid_kmt(i,j),1,-1
            if (dzt_bot < wombat%bottom_thickness) then
            k_bot = k
            dzt_bot = dzt_bot + dzt(i,j,k) ! [m]
            wombat%sedtemp(i,j) = wombat%sedtemp(i,j) + Temp(i,j,k) * dzt(i,j,k) ! [m*degC]
            wombat%sedsalt(i,j) = wombat%sedsalt(i,j) + Salt(i,j,k) * dzt(i,j,k) ! [m*psu]
            wombat%sedno3(i,j) = wombat%sedno3(i,j) + wombat%p_no3(i,j,k,tau) * dzt(i,j,k) ! [m*mol/kg]
            wombat%sedo2(i,j) = wombat%sedo2(i,j) + wombat%p_o2(i,j,k,tau) * dzt(i,j,k) ! [m*mol/kg]
            wombat%seddic(i,j) = wombat%seddic(i,j) + wombat%p_dic(i,j,k,tau) * dzt(i,j,k) ! [m*mol/kg]
            wombat%sedalk(i,j) = wombat%sedalk(i,j) + wombat%p_alk(i,j,k,tau) * dzt(i,j,k) ! [m*mol/kg]
            wombat%sedhtotal(i,j) = wombat%sedhtotal(i,j) + wombat%htotal(i,j,k) * dzt(i,j,k) ! [m*mol/kg]
            endif
        enddo
        ! Subtract off overshoot
        dzt_bot_os = dzt_bot - wombat%bottom_thickness
        wombat%sedtemp(i,j) = wombat%sedtemp(i,j) - Temp(i,j,k_bot) * dzt_bot_os ! [m*degC]
        wombat%sedsalt(i,j) = wombat%sedsalt(i,j) - Salt(i,j,k_bot) * dzt_bot_os ! [m*psu]
        wombat%sedno3(i,j) = wombat%sedno3(i,j) - wombat%p_no3(i,j,k_bot,tau) * dzt_bot_os ! [m*mol/kg]
        wombat%sedo2(i,j) = wombat%sedo2(i,j) - wombat%p_o2(i,j,k_bot,tau) * dzt_bot_os ! [m*mol/kg]
        wombat%seddic(i,j) = wombat%seddic(i,j) - wombat%p_dic(i,j,k_bot,tau) * dzt_bot_os ! [m*mol/kg]
        wombat%sedalk(i,j) = wombat%sedalk(i,j) - wombat%p_alk(i,j,k_bot,tau) * dzt_bot_os ! [m*mol/kg]
        wombat%sedhtotal(i,j) = wombat%sedhtotal(i,j) - wombat%htotal(i,j,k_bot) * dzt_bot_os ! [m*mol/kg]
        ! Convert to mol/kg
        wombat%sedtemp(i,j) = wombat%sedtemp(i,j) / wombat%bottom_thickness ! [degC]
        wombat%sedsalt(i,j) = wombat%sedsalt(i,j) / wombat%bottom_thickness ! [psu]
        wombat%sedno3(i,j) = wombat%sedno3(i,j) / wombat%bottom_thickness ! [mol/kg]
        wombat%sedo2(i,j) = wombat%sedo2(i,j) / wombat%bottom_thickness ! [mol/kg]
        wombat%seddic(i,j) = wombat%seddic(i,j) / wombat%bottom_thickness ! [mol/kg]
        wombat%sedalk(i,j) = wombat%sedalk(i,j) / wombat%bottom_thickness ! [mol/kg]
        wombat%sedhtotal(i,j) = wombat%sedhtotal(i,j) / wombat%bottom_thickness ! [mol/kg]

        ! Set seddep as full depth minus half the bottom thickness and sedmask from bottom layer
        k = grid_kmt(i,j)
        wombat%seddep(i,j) = max(0.0, wombat%zw(i,j,k) - (wombat%bottom_thickness / 2.0))
        wombat%sedmask(i,j) = grid_tmask(i,j,k)

        ! pjb: Sum the water column concentration of DIC and the organic carbon content of the
        ! sediment to approximate the interstitial (i.e., porewater) DIC concentration.
        ! We assume that the organic carbon content of the sediment (p_det_sediment) in mol/m2 is
        ! relevant over one meter, and therefore can be automatically converted to mol/m3 and then
        ! subsequently converted through the mol/kg using Rho_0. With this assumption these arrays
        ! can be added together.
        ! We add these arrays together to simulate the reducing conditions of organic-rich sediments,
        ! and to calculate a lower omega for calcite, which ensures greater rates of dissolution of
        ! CaCO3 within the sediment as organic matter accumulates.
        wombat%seddic(i,j) = wombat%seddic(i,j) + wombat%p_det_sediment(i,j,1) / wombat%bottom_thickness / wombat%Rho_0
      endif
    enddo; enddo

    call FMS_ocmip2_co2calc(CO2_dope_vec, wombat%sedmask(:,:), &
        wombat%sedtemp(:,:), wombat%sedsalt(:,:), &
        max(0.0, wombat%seddic(:,:)), &
        max(0.0, wombat%sedno3(:,:) / 16.), &
        wombat%sio2(:,:), & ! dts: This is currently constant, equal to wombat%sio2_surf
        max(0.0, wombat%sedalk(:,:)), &
        wombat%sedhtotal(:,:)*wombat%htotal_scale_lo, &
        wombat%sedhtotal(:,:)*wombat%htotal_scale_hi, &
        wombat%sedhtotal(:,:), &
        co2_calc=trim(co2_calc), zt=wombat%seddep(:,:), &
        co3_ion=wombat%sedco3(:,:), &
        omega_calc=wombat%sedomega_cal(:,:))

    do j = jsc,jec; do i = isc,iec;

      !!!~~~ Determine the maximum potential sedimentary remineralisation rate ~~~!!!
      fbc = wombat%bbioh ** (wombat%sedtemp(i,j))
      wombat%det_sed_remin(i,j) = wombat%detlrem_sed * fbc * wombat%p_det_sediment(i,j,1) ! [mol/m2/s]
      wombat%detfe_sed_remin(i,j) = wombat%detfelrem_sed * fbc * wombat%p_detfe_sediment(i,j,1) ! [mol/m2/s]

      !!!~~~ Benthic denitrification ~~~!!!
      if (do_benthic_denitrification) then
        ! sedimentary denitrification (Bohlen et al., 2012 Global Biogeochemical Cycles)
        !   Stoichiometry of 105.6 mol NO3 used per 122 mol organic carbon oxidised (Paulmier et al, 2009 BG)
        wombat%fdenit(i,j) = min(0.9, 122.0/105.6 * (0.083 + 0.21 &
                           * 0.98**((wombat%sedo2(i,j) - wombat%sedno3(i,j))/mmol_m3_to_mol_kg)))
        no3lim = 1.0 - exp(-max(0.0, wombat%sedno3(i,j))/mmol_m3_to_mol_kg)
        wombat%det_sed_denit(i,j) = wombat%det_sed_remin(i,j) * wombat%fdenit(i,j) * no3lim
      else
        wombat%det_sed_denit(i,j) = 0.0 ! [mol/m2/s]
        wombat%fdenit(i,j) = 0.0
      endif

      !!!~~~ Oxic remineralisation ~~~!!!
      o2lim = 1.0 - exp(-max(0.0, wombat%sedo2(i,j))/mmol_m3_to_mol_kg)
      wombat%det_sed_aerob(i,j) = wombat%det_sed_remin(i,j) * (1.0 - wombat%fdenit(i,j)) * o2lim

      !!!~~~ Real remineralisation rate and fdenit in sediments ~~~!!!
      wombat%det_sed_remin(i,j) = wombat%det_sed_denit(i,j) + wombat%det_sed_aerob(i,j)
      wombat%fdenit(i,j) = wombat%det_sed_denit(i,j) / (wombat%det_sed_remin(i,j) + epsi)
      !wombat%detfe_sed_remin(i,j) = wombat%det_sed_remin(i,j) &
      !                            * wombat%p_detfe_sediment(i,j,1)/(wombat%p_det_sediment(i,j,1) + epsi)

      !!!~~~ CaCO3 dissolution ~~~!!!
      if (do_caco3_dynamics) then
        wombat%caco3_sed_remin(i,j) = wombat%caco3lrem_sed * fbc * wombat%p_caco3_sediment(i,j,1) &
                                      * max((1.0-wombat%omegamax_sed), (1.0-wombat%sedomega_cal(i,j)))**(wombat%caco3rem_sedexp)
      else
        wombat%caco3_sed_remin(i,j) = wombat%caco3lrem_sed * fbc * wombat%p_caco3_sediment(i,j,1) &
                                      * (1.0 - 0.2081)**(wombat%caco3rem_sedexp)
      endif

      ! Remineralisation of sediments to supply nutrient fields.
      ! btf values are positive from the water column into the sediment.
      wombat%b_no3(i,j) = -16./122. * wombat%det_sed_remin(i,j) &
                        + 105.6/122.0 * wombat%det_sed_denit(i,j) ! [mol/m2/s]
      wombat%b_o2(i,j) = 164./122. * wombat%det_sed_aerob(i,j) ! [mol/m2/s]
      wombat%b_dic(i,j) = -1.0 * wombat%det_sed_remin(i,j) - wombat%caco3_sed_remin(i,j) ! [mol/m2/s]
      wombat%b_fe(i,j) = -1.0 * wombat%detfe_sed_remin(i,j) ! [mol/m2/s]
      wombat%b_alk(i,j) = -2.0 * wombat%caco3_sed_remin(i,j) - wombat%b_no3(i,j) ! [mol/m2/s]
      if (do_tracer_dicr) wombat%b_dicr(i,j) = wombat%b_dic(i,j) ! [mol/m2/s]
    enddo; enddo


    ! Apply remineralisation rates to sediment tracers
    !-----------------------------------------------------------------------
    do j = jsc,jec; do i = isc,iec;

      if (grid_kmt(i,j) > 0) then
        wombat%p_det_sediment(i,j,1) = wombat%p_det_sediment(i,j,1) - dt * wombat%det_sed_remin(i,j) ! [mol/m2]
        wombat%p_detfe_sediment(i,j,1) = wombat%p_detfe_sediment(i,j,1) - dt * wombat%detfe_sed_remin(i,j) ! [mol/m2]
        wombat%p_caco3_sediment(i,j,1) = wombat%p_caco3_sediment(i,j,1) - dt * wombat%caco3_sed_remin(i,j) ! [mol/m2]
      endif
    enddo; enddo

    call g_tracer_set_values(tracer_list, 'no3', 'btf', wombat%b_no3, isd, jsd)
    call g_tracer_set_values(tracer_list, 'o2', 'btf', wombat%b_o2, isd, jsd)
    call g_tracer_set_values(tracer_list, 'dic', 'btf', wombat%b_dic, isd, jsd)
    call g_tracer_set_values(tracer_list, 'fe', 'btf', wombat%b_fe, isd, jsd)
    call g_tracer_set_values(tracer_list, 'alk', 'btf', wombat%b_alk, isd, jsd)
    if (do_tracer_dicr) call g_tracer_set_values(tracer_list, 'dicr', 'btf', wombat%b_dicr, isd, jsd)


    !=======================================================================
    ! Send diagnostics
    !=======================================================================

    if (wombat%id_pco2 > 0) &
      used = g_send_data(wombat%id_pco2, wombat%pco2_csurf, model_time, &
          rmask=grid_tmask(:,:,1), is_in=isc, js_in=jsc, ie_in=iec, je_in=jec)

    if (wombat%id_htotal > 0) &
      used = g_send_data(wombat%id_htotal, wombat%htotal, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_omega_ara > 0) &
      used = g_send_data(wombat%id_omega_ara, wombat%omega_ara, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_omega_cal > 0) &
      used = g_send_data(wombat%id_omega_cal, wombat%omega_cal, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_co3 > 0) &
      used = g_send_data(wombat%id_co3, wombat%co3, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_co2_star > 0) &
      used = g_send_data(wombat%id_co2_star, wombat%co2_star, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_no3_vstf > 0) &
      used = g_send_data(wombat%id_no3_vstf, wombat%no3_vstf, model_time, &
          rmask=grid_tmask(:,:,1), is_in=isc, js_in=jsc, ie_in=iec, je_in=jec)

    if (wombat%id_dic_vstf > 0) &
      used = g_send_data(wombat%id_dic_vstf, wombat%dic_vstf, model_time, &
          rmask=grid_tmask(:,:,1), is_in=isc, js_in=jsc, ie_in=iec, je_in=jec)

    if (wombat%id_dicp_vstf > 0) &
      used = g_send_data(wombat%id_dicp_vstf, wombat%dic_vstf, model_time, &
          rmask=grid_tmask(:,:,1), is_in=isc, js_in=jsc, ie_in=iec, je_in=jec)

    if (wombat%id_alk_vstf > 0) &
      used = g_send_data(wombat%id_alk_vstf, wombat%alk_vstf, model_time, &
          rmask=grid_tmask(:,:,1), is_in=isc, js_in=jsc, ie_in=iec, je_in=jec)

    if (wombat%id_radbio > 0) &
      used = g_send_data(wombat%id_radbio, wombat%radbio, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_radmid > 0) &
      used = g_send_data(wombat%id_radmid, wombat%radmid, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_radmld > 0) &
      used = g_send_data(wombat%id_radmld, wombat%radmld, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_phy_mumax > 0) &
      used = g_send_data(wombat%id_phy_mumax, wombat%phy_mumax, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_phy_mu > 0) &
      used = g_send_data(wombat%id_phy_mu, wombat%phy_mu, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_pchl_mu > 0) &
      used = g_send_data(wombat%id_pchl_mu, wombat%pchl_mu, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_phy_kni > 0) &
      used = g_send_data(wombat%id_phy_kni, wombat%phy_kni, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_phy_kfe > 0) &
      used = g_send_data(wombat%id_phy_kfe, wombat%phy_kfe, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_phy_lpar > 0) &
      used = g_send_data(wombat%id_phy_lpar, wombat%phy_lpar, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_phy_lnit > 0) &
      used = g_send_data(wombat%id_phy_lnit, wombat%phy_lnit, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_phy_lfer > 0) &
      used = g_send_data(wombat%id_phy_lfer, wombat%phy_lfer, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_phy_dfeupt > 0) &
      used = g_send_data(wombat%id_phy_dfeupt, wombat%phy_dfeupt, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_tri_mumax > 0) &
      used = g_send_data(wombat%id_tri_mumax, wombat%tri_mumax, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_tri_lpar > 0) &
      used = g_send_data(wombat%id_tri_lpar, wombat%tri_lpar, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_tri_lfer > 0) &
      used = g_send_data(wombat%id_tri_lfer, wombat%tri_lfer, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_nitrfix > 0) &
      used = g_send_data(wombat%id_nitrfix, wombat%nitrfix, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_feIII > 0) &
      used = g_send_data(wombat%id_feIII, wombat%feIII, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_felig > 0) &
      used = g_send_data(wombat%id_felig, wombat%felig, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_ligK > 0) &
      used = g_send_data(wombat%id_ligK, wombat%ligK, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_fecol > 0) &
      used = g_send_data(wombat%id_fecol, wombat%fecol, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_fescaven > 0) &
      used = g_send_data(wombat%id_fescaven, wombat%fescaven, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_fecoag2det > 0) &
      used = g_send_data(wombat%id_fecoag2det, wombat%fecoag2det, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_fesources > 0) &
      used = g_send_data(wombat%id_fesources, wombat%fesources, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_fefloorsrc > 0) &
      used = g_send_data(wombat%id_fefloorsrc, wombat%fefloorsrc, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_fesinks > 0) &
      used = g_send_data(wombat%id_fesinks, wombat%fesinks, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_phy_feupreg > 0) &
      used = g_send_data(wombat%id_phy_feupreg, wombat%phy_feupreg, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_phy_fedoreg > 0) &
      used = g_send_data(wombat%id_phy_fedoreg, wombat%phy_fedoreg, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_phygrow > 0) &
      used = g_send_data(wombat%id_phygrow, wombat%phygrow, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_phymorl > 0) &
      used = g_send_data(wombat%id_phymorl, wombat%phymorl, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_phymorq > 0) &
      used = g_send_data(wombat%id_phymorq, wombat%phymorq, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_zooeps > 0) &
      used = g_send_data(wombat%id_zooeps, wombat%zooeps, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_zooprefphy > 0) &
      used = g_send_data(wombat%id_zooprefphy, wombat%zooprefphy, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_zooprefdet > 0) &
      used = g_send_data(wombat%id_zooprefdet, wombat%zooprefdet, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_zoograzphy > 0) &
      used = g_send_data(wombat%id_zoograzphy, wombat%zoograzphy, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_zoograzdet > 0) &
      used = g_send_data(wombat%id_zoograzdet, wombat%zoograzdet, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_zoomorl > 0) &
      used = g_send_data(wombat%id_zoomorl, wombat%zoomorl, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_zoomorq > 0) &
      used = g_send_data(wombat%id_zoomorq, wombat%zoomorq, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_zooexcrphy > 0) &
      used = g_send_data(wombat%id_zooexcrphy, wombat%zooexcrphy, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_zooexcrdet > 0) &
      used = g_send_data(wombat%id_zooexcrdet, wombat%zooexcrdet, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_zooassiphy > 0) &
      used = g_send_data(wombat%id_zooassiphy, wombat%zooassiphy, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_zooassidet > 0) &
      used = g_send_data(wombat%id_zooassidet, wombat%zooassidet, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_zooegesphy > 0) &
      used = g_send_data(wombat%id_zooegesphy, wombat%zooegesphy, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_zooegesdet > 0) &
      used = g_send_data(wombat%id_zooegesdet, wombat%zooegesdet, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_reminr > 0) &
      used = g_send_data(wombat%id_reminr, wombat%reminr, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_detremi > 0) &
      used = g_send_data(wombat%id_detremi, wombat%detremi, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_detferemi > 0) &
      used = g_send_data(wombat%id_detferemi, wombat%detferemi, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_pic2poc > 0) &
      used = g_send_data(wombat%id_pic2poc, wombat%pic2poc, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_dissratcal > 0) &
      used = g_send_data(wombat%id_dissratcal, wombat%dissratcal, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_dissratara > 0) &
      used = g_send_data(wombat%id_dissratara, wombat%dissratara, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_dissratpoc > 0) &
      used = g_send_data(wombat%id_dissratpoc, wombat%dissratpoc, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_zoodiss > 0) &
      used = g_send_data(wombat%id_zoodiss, wombat%zoodiss, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_caldiss > 0) &
      used = g_send_data(wombat%id_caldiss, wombat%caldiss, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_aradiss > 0) &
      used = g_send_data(wombat%id_aradiss, wombat%aradiss, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_pocdiss > 0) &
      used = g_send_data(wombat%id_pocdiss, wombat%pocdiss, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_npp3d > 0) &
      used = g_send_data(wombat%id_npp3d, wombat%npp3d, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_zsp3d > 0) &
      used = g_send_data(wombat%id_zsp3d, wombat%zsp3d, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_det_sed_remin > 0) &
      used = g_send_data(wombat%id_det_sed_remin, wombat%det_sed_remin, model_time, &
          rmask=grid_tmask(:,:,1), is_in=isc, js_in=jsc, ie_in=iec, je_in=jec)

    if (wombat%id_det_sed_aerob > 0) &
      used = g_send_data(wombat%id_det_sed_aerob, wombat%det_sed_aerob, model_time, &
          rmask=grid_tmask(:,:,1), is_in=isc, js_in=jsc, ie_in=iec, je_in=jec)

    if (wombat%id_det_sed_denit > 0) &
      used = g_send_data(wombat%id_det_sed_denit, wombat%det_sed_denit * 105.6/122.0, model_time, &
          rmask=grid_tmask(:,:,1), is_in=isc, js_in=jsc, ie_in=iec, je_in=jec)

    if (wombat%id_fdenit > 0) &
      used = g_send_data(wombat%id_fdenit, wombat%fdenit, model_time, &
          rmask=grid_tmask(:,:,1), is_in=isc, js_in=jsc, ie_in=iec, je_in=jec)

    if (wombat%id_detfe_sed_remin > 0) &
      used = g_send_data(wombat%id_detfe_sed_remin, wombat%detfe_sed_remin, model_time, &
          rmask=grid_tmask(:,:,1), is_in=isc, js_in=jsc, ie_in=iec, je_in=jec)

    if (wombat%id_caco3_sed_remin > 0) &
      used = g_send_data(wombat%id_caco3_sed_remin, wombat%caco3_sed_remin, model_time, &
          rmask=grid_tmask(:,:,1), is_in=isc, js_in=jsc, ie_in=iec, je_in=jec)

    if (wombat%id_zeuphot > 0) &
      used = g_send_data(wombat%id_zeuphot, wombat%zeuphot, model_time, &
          rmask=grid_tmask(:,:,1), is_in=isc, js_in=jsc, ie_in=iec, je_in=jec)

    if (wombat%id_seddep > 0) &
      used = g_send_data(wombat%id_seddep, wombat%seddep, model_time, &
          rmask=grid_tmask(:,:,1), is_in=isc, js_in=jsc, ie_in=iec, je_in=jec)

    if (wombat%id_sedmask > 0) &
      used = g_send_data(wombat%id_sedmask, wombat%sedmask, model_time, &
          rmask=grid_tmask(:,:,1), is_in=isc, js_in=jsc, ie_in=iec, je_in=jec)

    if (wombat%id_sedtemp > 0) &
      used = g_send_data(wombat%id_sedtemp, wombat%sedtemp, model_time, &
          rmask=grid_tmask(:,:,1), is_in=isc, js_in=jsc, ie_in=iec, je_in=jec)

    if (wombat%id_sedsalt > 0) &
      used = g_send_data(wombat%id_sedsalt, wombat%sedsalt, model_time, &
          rmask=grid_tmask(:,:,1), is_in=isc, js_in=jsc, ie_in=iec, je_in=jec)

    if (wombat%id_sedno3 > 0) &
      used = g_send_data(wombat%id_sedno3, wombat%sedno3, model_time, &
          rmask=grid_tmask(:,:,1), is_in=isc, js_in=jsc, ie_in=iec, je_in=jec)

    if (wombat%id_sedo2 > 0) &
      used = g_send_data(wombat%id_sedo2, wombat%sedo2, model_time, &
          rmask=grid_tmask(:,:,1), is_in=isc, js_in=jsc, ie_in=iec, je_in=jec)

    if (wombat%id_seddic > 0) &
      used = g_send_data(wombat%id_seddic, wombat%seddic, model_time, &
          rmask=grid_tmask(:,:,1), is_in=isc, js_in=jsc, ie_in=iec, je_in=jec)

    if (wombat%id_sedalk > 0) &
      used = g_send_data(wombat%id_sedalk, wombat%sedalk, model_time, &
          rmask=grid_tmask(:,:,1), is_in=isc, js_in=jsc, ie_in=iec, je_in=jec)

    if (wombat%id_sedhtotal > 0) &
      used = g_send_data(wombat%id_sedhtotal, wombat%sedhtotal, model_time, &
          rmask=grid_tmask(:,:,1), is_in=isc, js_in=jsc, ie_in=iec, je_in=jec)

    if (wombat%id_sedco3 > 0) &
      used = g_send_data(wombat%id_sedco3, wombat%sedco3, model_time, &
          rmask=grid_tmask(:,:,1), is_in=isc, js_in=jsc, ie_in=iec, je_in=jec)

    if (wombat%id_sedomega_cal > 0) &
      used = g_send_data(wombat%id_sedomega_cal, wombat%sedomega_cal, model_time, &
          rmask=grid_tmask(:,:,1), is_in=isc, js_in=jsc, ie_in=iec, je_in=jec)

    deallocate(kmeuph, k100)

  end subroutine generic_WOMBATlite_update_from_source

  !#######################################################################
  !
  ! <SUBROUTINE NAME="generic_WOMBATlite_set_boundary_values">
  !  <OVERVIEW>
  !   Calculate and set coupler values at the surface / bottom
  !  </OVERVIEW>
  !
  !  <DESCRIPTION>
  !   Calculate and set coupler values at the surface / bottom of the ocean.
  !   User must provide the calculations for these boundary values.
  !  </DESCRIPTION>
  !
  !  <TEMPLATE>
  !   call generic_WOMBATlite_set_boundary_values(tracer_list, SST, SSS, rho, ilb, jlb, tau, dzt)
  !  </TEMPLATE>
  !
  !  <IN NAME="tracer_list" TYPE="type(g_tracer_type), pointer">
  !   Pointer to the head of generic tracer list.
  !  </IN>
  !
  !  <IN NAME="ilb,jlb" TYPE="integer">
  !   Lower bounds of x and y extents of input arrays on data domain
  !  </IN>
  !
  !  <IN NAME="SST" TYPE="real, dimension(ilb:,jlb:)">
  !   Sea Surface Temperature
  !  </IN>
  !
  !  <IN NAME="SSS" TYPE="real, dimension(ilb:,jlb:)">
  !   Sea Surface Salinity
  !  </IN>
  !
  !  <IN NAME="rho" TYPE="real, dimension(ilb:,jlb:,:,:)">
  !   Ocean density
  !  </IN>
  !
  !  <IN NAME="tau" TYPE="integer">
  !   Time step index of %field
  !  </IN>
  !
  !  <IN NAME="dzt" TYPE="real, dimension(ilb:,jlb:,:)">
  !   Layer thickness
  !  </IN>
  ! </SUBROUTINE>
  !
  subroutine generic_WOMBATlite_set_boundary_values(tracer_list, SST, SSS, rho, ilb, jlb, tau, dzt)
    type(g_tracer_type), pointer, intent(in)           :: tracer_list
    real, dimension(ilb:,jlb:), intent(in)             :: SST, SSS
    real, dimension(ilb:,jlb:,:,:), intent(in)         :: rho
    integer, intent(in)                                :: ilb, jlb, tau
    real, dimension(ilb:,jlb:,:), optional, intent(in) :: dzt

    integer                                 :: isc, iec, jsc, jec, isd, ied, jsd, jed, nk, ntau, i, j
    real                                    :: sal, ST, o2_solubility
    real                                    :: tt, tk, ts, ts2, ts3, ts4, ts5
    real                                    :: mmol_m3_to_mol_kg
    real, dimension(:,:,:), pointer         :: grid_tmask
    character(len=fm_string_len), parameter :: sub_name = 'generic_WOMBATlite_set_boundary_values'

    ! Get the necessary properties
    call g_tracer_get_common(isc, iec, jsc, jec, isd, ied, jsd, jed, nk, ntau, &
        grid_tmask=grid_tmask)

    call g_tracer_get_pointer(tracer_list, 'o2', 'field', wombat%p_o2)

    ! Some unit conversion factors
    mmol_m3_to_mol_kg = 1.e-3 / wombat%Rho_0

    ! nnz: Since the generic_WOMBATlite_update_from_source() subroutine is called by this time
    ! the following if block is not really necessary (since this calculation is already done in
    ! source).
    ! It is only neccessary if source routine is commented out for debugging.
    ! Note: In order for this to work we should NOT zero out the coupler values for generic tracers
    ! This zeroing is done for non-generic TOPAZ by calling zero_ocean_sfc.
    ! Since the coupler values here are non-cumulative there is no need to zero them out anyway.
    if (wombat%init .OR. wombat%force_update_fluxes) then
      ! Get necessary fields
      call g_tracer_get_pointer(tracer_list, 'dic', 'field', wombat%p_dic) ! [mol/kg]
      call g_tracer_get_pointer(tracer_list, 'no3', 'field', wombat%p_no3) ! [mol/kg]
      call g_tracer_get_pointer(tracer_list, 'alk', 'field', wombat%p_alk) ! [mol/kg]

      do j = jsc, jec; do i = isc, iec
          wombat%htotallo(i,j) = wombat%htotal_scale_lo * wombat%htotal(i,j,1)
          wombat%htotalhi(i,j) = wombat%htotal_scale_hi * wombat%htotal(i,j,1)
      enddo; enddo

      if ((trim(co2_calc) == 'mocsy') .and. (.not. present(dzt))) then
        call mpp_error(FATAL,"mocsy method of co2_calc needs dzt to be passed to the "// &
            "FMS_ocmip2_co2calc subroutine.")
      endif

      call FMS_ocmip2_co2calc(CO2_dope_vec, grid_tmask(:,:,1), &
          SST(:,:), SSS(:,:), &
          max(0.0, wombat%p_dic(:,:,1,tau)), &
          max(0.0, wombat%p_no3(:,:,1,tau) / 16.), &
          wombat%sio2(:,:), &
          max(0.0, wombat%p_alk(:,:,1,tau)), &
          wombat%htotallo(:,:), wombat%htotalhi(:,:), &
          wombat%htotal(:,:,1), &
          co2_calc=trim(co2_calc), &
          zt=dzt(:,:,1), &
          co2star=wombat%co2_csurf(:,:), alpha=wombat%co2_alpha(:,:), co3_ion=wombat%co3(:,:,1), &
          pCO2surf=wombat%pco2_csurf(:,:), omega_arag=wombat%omega_ara(:,:,1), omega_calc=wombat%omega_cal(:,:,1))

      call g_tracer_set_values(tracer_list, 'dic', 'alpha', wombat%co2_alpha, isd, jsd)
      call g_tracer_set_values(tracer_list, 'dic', 'csurf', wombat%co2_csurf, isd, jsd)

      ! nnz: If source is called uncomment the following
      wombat%init = .false. !nnz: This is necessary since the above calls appear in source subroutine too.
    endif

    call g_tracer_get_values(tracer_list, 'dic', 'alpha', wombat%co2_alpha ,isd, jsd)
    call g_tracer_get_values(tracer_list, 'dic', 'csurf', wombat%co2_csurf ,isd, jsd)

    do j=jsc,jec ; do i=isc,iec
      !-----------------------------------------------------------------------
      !  Compute the Schmidt number of O2 in seawater using Wanninkhof (2014)
      !-----------------------------------------------------------------------
      ST = SST(i,j)
      wombat%co2_sc_no(i,j) = wombat%a1_co2 + ST * (wombat%a2_co2 + ST * (wombat%a3_co2 + ST &
          * (wombat%a4_co2 + ST * wombat%a5_co2))) * grid_tmask(i,j,1)

      wombat%co2_alpha(i,j) = wombat%co2_alpha(i,j) * wombat%Rho_0 !nnz: MOM has rho(i,j,1,tau)
      wombat%co2_csurf(i,j) = wombat%co2_csurf(i,j) * wombat%Rho_0 !nnz: MOM has rho(i,j,1,tau)
    enddo; enddo

    ! Set %csurf, %alpha and %sc_no for these tracers. This will mark them
    ! for sending fluxes to coupler
    call g_tracer_set_values(tracer_list, 'dic', 'alpha', wombat%co2_alpha, isd, jsd)
    call g_tracer_set_values(tracer_list, 'dic', 'csurf', wombat%co2_csurf, isd, jsd)
    call g_tracer_set_values(tracer_list, 'dic', 'sc_no', wombat%co2_sc_no, isd, jsd)

    call g_tracer_get_values(tracer_list, 'o2', 'alpha', wombat%o2_alpha, isd, jsd)
    call g_tracer_get_values(tracer_list, 'o2', 'csurf', wombat%o2_csurf ,isd, jsd)

    do j=jsc,jec ; do i=isc,iec
      !-----------------------------------------------------------------------
      ! Compute the oxygen saturation concentration at 1 atm total
      ! pressure in mol/kg given the temperature (t, in deg C) and
      ! the salinity (s, in permil)
      !
      ! From Garcia and Gordon (1992), Limnology and Oceonography.
      ! The formula used is from page 1310, eq (8).
      !
      ! *** Note: the "a3*ts^2" term (in the paper) is incorrect. ***
      ! *** It shouldn't be there.                                ***
      !
      ! o2_saturation is defined between T(freezing) <= T <= 40 deg C and
      !                                   0 permil <= S <= 42 permil
      ! We impose these bounds here.
      !
      ! check value: T = 10 deg C, S = 35 permil,
      !              o2_saturation = 0.282015 mol m-3
      !-----------------------------------------------------------------------
      sal = SSS(i,j) ; ST = SST(i,j)

      ! jgj 2015/05/14 impose temperature and salinity bounds for o2sat
      sal = min(42.0, max(0.0, sal))
      tt = 298.15 - min(40.0, max(-2.0, ST))
      tk = 273.15 + min(40.0, max(-2.0, ST))
      ts = log(tt / tk)
      ts2 = ts  * ts
      ts3 = ts2 * ts
      ts4 = ts3 * ts
      ts5 = ts4 * ts

      ! Note that we divide by 0.20946 to convert mol m-3 to mol m-3 atm-1
      o2_solubility = (1000.0/22391.6) * grid_tmask(i,j,1) *  & !convert from ml/l to mol m-3
          exp( wombat%a_0 + wombat%a_1*ts + wombat%a_2*ts2 + wombat%a_3*ts3 + wombat%a_4*ts4 + &
              wombat%a_5*ts5 + (wombat%b_0 + wombat%b_1*ts + wombat%b_2*ts2 + wombat%b_3*ts3 + &
              wombat%c_0*sal)*sal) / 0.20946

      !-----------------------------------------------------------------------
      !  Compute the Schmidt number of O2 in seawater using Wanninkhof (2014)
      !-----------------------------------------------------------------------
      wombat%o2_sc_no(i,j) = wombat%a1_o2 + ST * (wombat%a2_o2 + ST * (wombat%a3_o2 + ST &
          * (wombat%a4_o2 + ST * wombat%a5_o2))) * grid_tmask(i,j,1)

      wombat%o2_alpha(i,j) = o2_solubility ! already in mol/m3 atm-1 (see above)
      wombat%o2_csurf(i,j) = wombat%p_o2(i,j,1,tau) * wombat%Rho_0 !nnz: MOM has rho(i,j,1,tau)
    enddo; enddo

    ! Set %csurf, %alpha and %sc_no for these tracers. This will mark them
    ! for sending fluxes to coupler
    call g_tracer_set_values(tracer_list, 'o2', 'alpha', wombat%o2_alpha, isd, jsd)
    call g_tracer_set_values(tracer_list, 'o2', 'csurf', wombat%o2_csurf, isd, jsd)
    call g_tracer_set_values(tracer_list, 'o2', 'sc_no', wombat%o2_sc_no, isd, jsd)

  end subroutine generic_WOMBATlite_set_boundary_values

  !#######################################################################
  !
  ! <SUBROUTINE NAME="generic_WOMBATlite_end">
  !  <OVERVIEW>
  !   End the module.
  !  </OVERVIEW>
  !
  !  <DESCRIPTION>
  !   Deallocate all work arrays
  !  </DESCRIPTION>
  !
  !  <TEMPLATE>
  !   call generic_WOMBATlite_end
  !  </TEMPLATE>
  ! </SUBROUTINE>
  !
  subroutine generic_WOMBATlite_end
    character(len=fm_string_len), parameter :: sub_name = 'generic_WOMBATlite_end'

    call user_deallocate_arrays

  end subroutine generic_WOMBATlite_end

  !#######################################################################
  !
  ! This is an internal sub, not a public interface.
  ! Allocate all the work arrays to be used in this module.
  !
  subroutine user_allocate_arrays
    integer :: isc, iec, jsc, jec, isd, ied, jsd, jed, nk, ntau

    call g_tracer_get_common(isc, iec, jsc, jec, isd, ied, jsd, jed, nk, ntau)

    ! Used in ocmip2_co2calc
    CO2_dope_vec%isc = isc; CO2_dope_vec%iec = iec
    CO2_dope_vec%jsc = jsc; CO2_dope_vec%jec = jec
    CO2_dope_vec%isd = isd; CO2_dope_vec%ied = ied
    CO2_dope_vec%jsd = jsd; CO2_dope_vec%jed = jed

    allocate(wombat%htotallo(isd:ied, jsd:jed)); wombat%htotallo(:,:)=0.0
    allocate(wombat%htotalhi(isd:ied, jsd:jed)); wombat%htotalhi(:,:)=0.0
    allocate(wombat%htotal(isd:ied, jsd:jed, 1:nk)); wombat%htotal(:,:,:)=wombat%htotal_in
    allocate(wombat%omega_ara(isd:ied, jsd:jed, 1:nk)); wombat%omega_ara(:,:,:)=1.0
    allocate(wombat%omega_cal(isd:ied, jsd:jed, 1:nk)); wombat%omega_cal(:,:,:)=1.0
    allocate(wombat%co3(isd:ied, jsd:jed, 1:nk)); wombat%co3(:,:,:)=0.0
    allocate(wombat%co2_star(isd:ied, jsd:jed, 1:nk)); wombat%co2_star(:,:,:)=0.0
    allocate(wombat%sio2(isd:ied, jsd:jed)); wombat%sio2(:,:)=wombat%sio2_surf
    allocate(wombat%co2_csurf(isd:ied, jsd:jed)); wombat%co2_csurf(:,:)=0.0
    allocate(wombat%co2_alpha(isd:ied, jsd:jed)); wombat%co2_alpha(:,:)=0.0
    allocate(wombat%co2_sc_no(isd:ied, jsd:jed)); wombat%co2_sc_no(:,:)=0.0
    allocate(wombat%pco2_csurf(isd:ied, jsd:jed)); wombat%pco2_csurf(:,:)=0.0
    allocate(wombat%o2_csurf(isd:ied, jsd:jed)); wombat%o2_csurf(:,:)=0.0
    allocate(wombat%o2_alpha(isd:ied, jsd:jed)); wombat%o2_alpha(:,:)=0.0
    allocate(wombat%o2_sc_no(isd:ied, jsd:jed)); wombat%o2_sc_no(:,:)=0.0
    allocate(wombat%no3_vstf(isd:ied, jsd:jed)); wombat%no3_vstf(:,:)=0.0
    allocate(wombat%dic_vstf(isd:ied, jsd:jed)); wombat%dic_vstf(:,:)=0.0
    allocate(wombat%alk_vstf(isd:ied, jsd:jed)); wombat%alk_vstf(:,:)=0.0

    allocate(wombat%b_no3(isd:ied, jsd:jed)); wombat%b_no3(:,:)=0.0
    allocate(wombat%b_o2(isd:ied, jsd:jed)); wombat%b_o2(:,:)=0.0
    allocate(wombat%b_dic(isd:ied, jsd:jed)); wombat%b_dic(:,:)=0.0
    allocate(wombat%b_fe(isd:ied, jsd:jed)); wombat%b_fe(:,:)=0.0
    allocate(wombat%b_alk(isd:ied, jsd:jed)); wombat%b_alk(:,:)=0.0
    if (do_tracer_dicr) then
        allocate(wombat%b_dicr(isd:ied, jsd:jed))
        wombat%b_dicr(:,:)=0.0
    endif

    allocate(wombat%radbio(isd:ied, jsd:jed, 1:nk)); wombat%radbio(:,:,:)=0.0
    allocate(wombat%radmid(isd:ied, jsd:jed, 1:nk)); wombat%radmid(:,:,:)=0.0
    allocate(wombat%radmld(isd:ied, jsd:jed, 1:nk)); wombat%radmld(:,:,:)=0.0
    allocate(wombat%npp3d(isd:ied, jsd:jed, 1:nk)); wombat%npp3d(:,:,:)=0.0
    allocate(wombat%zsp3d(isd:ied, jsd:jed, 1:nk)); wombat%zsp3d(:,:,:)=0.0
    allocate(wombat%phy_mumax(isd:ied, jsd:jed, 1:nk)); wombat%phy_mumax(:,:,:)=0.0
    allocate(wombat%phy_mu(isd:ied, jsd:jed, 1:nk)); wombat%phy_mu(:,:,:)=0.0
    allocate(wombat%pchl_mu(isd:ied, jsd:jed, 1:nk)); wombat%pchl_mu(:,:,:)=0.0
    allocate(wombat%phy_kni(isd:ied, jsd:jed, 1:nk)); wombat%phy_kni(:,:,:)=0.0
    allocate(wombat%phy_kfe(isd:ied, jsd:jed, 1:nk)); wombat%phy_kfe(:,:,:)=0.0
    allocate(wombat%phy_lpar(isd:ied, jsd:jed, 1:nk)); wombat%phy_lpar(:,:,:)=0.0
    allocate(wombat%phy_lnit(isd:ied, jsd:jed, 1:nk)); wombat%phy_lnit(:,:,:)=0.0
    allocate(wombat%phy_lfer(isd:ied, jsd:jed, 1:nk)); wombat%phy_lfer(:,:,:)=0.0
    allocate(wombat%phy_dfeupt(isd:ied, jsd:jed, 1:nk)); wombat%phy_dfeupt(:,:,:)=0.0
    allocate(wombat%tri_mumax(isd:ied, jsd:jed, 1:nk)); wombat%tri_mumax(:,:,:)=0.0
    allocate(wombat%tri_lpar(isd:ied, jsd:jed, 1:nk)); wombat%tri_lpar(:,:,:)=0.0
    allocate(wombat%tri_lfer(isd:ied, jsd:jed, 1:nk)); wombat%tri_lfer(:,:,:)=0.0
    allocate(wombat%nitrfix(isd:ied, jsd:jed, 1:nk)); wombat%nitrfix(:,:,:)=0.0
    allocate(wombat%feIII(isd:ied, jsd:jed, 1:nk)); wombat%feIII(:,:,:)=0.0
    allocate(wombat%felig(isd:ied, jsd:jed, 1:nk)); wombat%felig(:,:,:)=0.0
    allocate(wombat%ligK(isd:ied, jsd:jed, 1:nk)); wombat%ligK(:,:,:)=0.0
    allocate(wombat%fecol(isd:ied, jsd:jed, 1:nk)); wombat%fecol(:,:,:)=0.0
    allocate(wombat%fescaven(isd:ied, jsd:jed, 1:nk)); wombat%fescaven(:,:,:)=0.0
    allocate(wombat%fecoag2det(isd:ied, jsd:jed, 1:nk)); wombat%fecoag2det(:,:,:)=0.0
    allocate(wombat%fesources(isd:ied, jsd:jed, 1:nk)); wombat%fesources(:,:,:)=0.0
    allocate(wombat%fefloorsrc(isd:ied, jsd:jed, 1:nk)); wombat%fefloorsrc(:,:,:)=0.0
    allocate(wombat%fesinks(isd:ied, jsd:jed, 1:nk)); wombat%fesinks(:,:,:)=0.0
    allocate(wombat%phy_feupreg(isd:ied, jsd:jed, 1:nk)); wombat%phy_feupreg(:,:,:)=0.0
    allocate(wombat%phy_fedoreg(isd:ied, jsd:jed, 1:nk)); wombat%phy_fedoreg(:,:,:)=0.0
    allocate(wombat%phygrow(isd:ied, jsd:jed, 1:nk)); wombat%phygrow(:,:,:)=0.0
    allocate(wombat%phymorl(isd:ied, jsd:jed, 1:nk)); wombat%phymorl(:,:,:)=0.0
    allocate(wombat%phymorq(isd:ied, jsd:jed, 1:nk)); wombat%phymorq(:,:,:)=0.0
    allocate(wombat%zooeps(isd:ied, jsd:jed, 1:nk)); wombat%zooeps(:,:,:)=0.0
    allocate(wombat%zooprefphy(isd:ied, jsd:jed, 1:nk)); wombat%zooprefphy(:,:,:)=0.0
    allocate(wombat%zooprefdet(isd:ied, jsd:jed, 1:nk)); wombat%zooprefdet(:,:,:)=0.0
    allocate(wombat%zoograzphy(isd:ied, jsd:jed, 1:nk)); wombat%zoograzphy(:,:,:)=0.0
    allocate(wombat%zoograzdet(isd:ied, jsd:jed, 1:nk)); wombat%zoograzdet(:,:,:)=0.0
    allocate(wombat%zoomorl(isd:ied, jsd:jed, 1:nk)); wombat%zoomorl(:,:,:)=0.0
    allocate(wombat%zoomorq(isd:ied, jsd:jed, 1:nk)); wombat%zoomorq(:,:,:)=0.0
    allocate(wombat%zooexcrphy(isd:ied, jsd:jed, 1:nk)); wombat%zooexcrphy(:,:,:)=0.0
    allocate(wombat%zooexcrdet(isd:ied, jsd:jed, 1:nk)); wombat%zooexcrdet(:,:,:)=0.0
    allocate(wombat%zooassiphy(isd:ied, jsd:jed, 1:nk)); wombat%zooassiphy(:,:,:)=0.0
    allocate(wombat%zooassidet(isd:ied, jsd:jed, 1:nk)); wombat%zooassidet(:,:,:)=0.0
    allocate(wombat%zooegesphy(isd:ied, jsd:jed, 1:nk)); wombat%zooegesphy(:,:,:)=0.0
    allocate(wombat%zooegesdet(isd:ied, jsd:jed, 1:nk)); wombat%zooegesdet(:,:,:)=0.0
    allocate(wombat%reminr(isd:ied, jsd:jed, 1:nk)); wombat%reminr(:,:,:)=0.0
    allocate(wombat%detremi(isd:ied, jsd:jed, 1:nk)); wombat%detremi(:,:,:)=0.0
    allocate(wombat%detferemi(isd:ied, jsd:jed, 1:nk)); wombat%detferemi(:,:,:)=0.0
    allocate(wombat%pic2poc(isd:ied, jsd:jed, 1:nk)); wombat%pic2poc(:,:,:)=0.0
    allocate(wombat%dissratcal(isd:ied, jsd:jed, 1:nk)); wombat%dissratcal(:,:,:)=0.0
    allocate(wombat%dissratara(isd:ied, jsd:jed, 1:nk)); wombat%dissratara(:,:,:)=0.0
    allocate(wombat%dissratpoc(isd:ied, jsd:jed, 1:nk)); wombat%dissratpoc(:,:,:)=0.0
    allocate(wombat%zoodiss(isd:ied, jsd:jed, 1:nk)); wombat%zoodiss(:,:,:)=0.0
    allocate(wombat%caldiss(isd:ied, jsd:jed, 1:nk)); wombat%caldiss(:,:,:)=0.0
    allocate(wombat%aradiss(isd:ied, jsd:jed, 1:nk)); wombat%aradiss(:,:,:)=0.0
    allocate(wombat%pocdiss(isd:ied, jsd:jed, 1:nk)); wombat%pocdiss(:,:,:)=0.0
    allocate(wombat%det_sed_remin(isd:ied, jsd:jed)); wombat%det_sed_remin(:,:)=0.0
    allocate(wombat%det_sed_aerob(isd:ied, jsd:jed)); wombat%det_sed_aerob(:,:)=0.0
    allocate(wombat%det_sed_denit(isd:ied, jsd:jed)); wombat%det_sed_denit(:,:)=0.0
    allocate(wombat%det_sed_burial(isd:ied, jsd:jed)); wombat%det_sed_burial(:,:)=0.0
    allocate(wombat%det_btm(isd:ied, jsd:jed)); wombat%det_btm(:,:)=0.0
    allocate(wombat%fbury(isd:ied, jsd:jed)); wombat%fbury(:,:)=0.0
    allocate(wombat%ffebury(isd:ied, jsd:jed)); wombat%ffebury(:,:)=0.0
    allocate(wombat%fdenit(isd:ied, jsd:jed)); wombat%fdenit(:,:)=0.0
    allocate(wombat%detfe_sed_remin(isd:ied, jsd:jed)); wombat%detfe_sed_remin(:,:)=0.0
    allocate(wombat%detfe_sed_burial(isd:ied, jsd:jed)); wombat%detfe_sed_burial(:,:)=0.0
    allocate(wombat%detfe_btm(isd:ied, jsd:jed)); wombat%detfe_btm(:,:)=0.0
    allocate(wombat%detw_btm(isd:ied, jsd:jed)); wombat%detw_btm(:,:)=0.0
    allocate(wombat%caco3_sed_remin(isd:ied, jsd:jed)); wombat%caco3_sed_remin(:,:)=0.0
    allocate(wombat%caco3_sed_burial(isd:ied, jsd:jed)); wombat%caco3_sed_burial(:,:)=0.0
    allocate(wombat%caco3_btm(isd:ied, jsd:jed)); wombat%caco3_btm(:,:)=0.0
    allocate(wombat%zw(isd:ied, jsd:jed, 1:nk)); wombat%zw(:,:,:)=0.0
    allocate(wombat%zm(isd:ied, jsd:jed, 1:nk)); wombat%zm(:,:,:)=0.0

    allocate(wombat%zeuphot(isd:ied, jsd:jed)); wombat%zeuphot(:,:)=0.0
    allocate(wombat%seddep(isd:ied, jsd:jed)); wombat%seddep(:,:)=0.0
    allocate(wombat%sedmask(isd:ied, jsd:jed)); wombat%sedmask(:,:)=0.0
    allocate(wombat%sedtemp(isd:ied, jsd:jed)); wombat%sedtemp(:,:)=0.0
    allocate(wombat%sedsalt(isd:ied, jsd:jed)); wombat%sedsalt(:,:)=0.0
    allocate(wombat%sedno3(isd:ied, jsd:jed)); wombat%sedno3(:,:)=0.0
    allocate(wombat%sedo2(isd:ied, jsd:jed)); wombat%sedo2(:,:)=0.0
    allocate(wombat%seddic(isd:ied, jsd:jed)); wombat%seddic(:,:)=0.0
    allocate(wombat%sedalk(isd:ied, jsd:jed)); wombat%sedalk(:,:)=0.0
    allocate(wombat%sedhtotal(isd:ied, jsd:jed)); wombat%sedhtotal(:,:)=0.0
    allocate(wombat%sedco3(isd:ied, jsd:jed)); wombat%sedco3(:,:)=0.0
    allocate(wombat%sedomega_cal(isd:ied, jsd:jed)); wombat%sedomega_cal(:,:)=0.0

  end subroutine user_allocate_arrays

  !#######################################################################
  !
  !   This is an internal sub, not a public interface.
  !   Deallocate all the work arrays allocated by user_allocate_arrays.
  !
  subroutine user_deallocate_arrays

    deallocate( &
        wombat%htotallo, &
        wombat%htotalhi, &
        wombat%htotal, &
        wombat%omega_ara, &
        wombat%omega_cal, &
        wombat%sio2, &
        wombat%co3, &
        wombat%co2_star, &
        wombat%co2_csurf, &
        wombat%co2_alpha, &
        wombat%co2_sc_no, &
        wombat%pco2_csurf, &
        wombat%o2_csurf, &
        wombat%o2_alpha, &
        wombat%o2_sc_no, &
        wombat%no3_vstf, &
        wombat%dic_vstf, &
        wombat%alk_vstf)

    deallocate( &
        wombat%b_no3, &
        wombat%b_o2, &
        wombat%b_dic, &
        wombat%b_fe, &
        wombat%b_alk)
    if (do_tracer_dicr) deallocate(wombat%b_dicr)

    deallocate( &
        wombat%radbio, &
        wombat%radmid, &
        wombat%radmld, &
        wombat%npp3d, &
        wombat%zsp3d, &
        wombat%phy_mumax, &
        wombat%phy_mu, &
        wombat%pchl_mu, &
        wombat%phy_kni, &
        wombat%phy_kfe, &
        wombat%phy_lpar, &
        wombat%phy_lnit, &
        wombat%phy_lfer, &
        wombat%phy_dfeupt, &
        wombat%tri_mumax, &
        wombat%tri_lpar, &
        wombat%tri_lfer, &
        wombat%nitrfix, &
        wombat%feIII, &
        wombat%felig, &
        wombat%ligK, &
        wombat%fecol, &
        wombat%fescaven, &
        wombat%fecoag2det, &
        wombat%fesources, &
        wombat%fefloorsrc, &
        wombat%fesinks, &
        wombat%phy_feupreg, &
        wombat%phy_fedoreg, &
        wombat%phygrow, &
        wombat%phymorl, &
        wombat%phymorq, &
        wombat%zooprefphy, &
        wombat%zooprefdet, &
        wombat%zoograzphy, &
        wombat%zoograzdet, &
        wombat%zoomorl, &
        wombat%zoomorq, &
        wombat%zooeps, &
        wombat%zooexcrphy, &
        wombat%zooexcrdet, &
        wombat%zooassiphy, &
        wombat%zooassidet, &
        wombat%zooegesphy, &
        wombat%zooegesdet, &
        wombat%reminr, &
        wombat%detremi, &
        wombat%detferemi, &
        wombat%pic2poc, &
        wombat%dissratcal, &
        wombat%dissratara, &
        wombat%dissratpoc, &
        wombat%zoodiss, &
        wombat%caldiss, &
        wombat%aradiss, &
        wombat%pocdiss, &
        wombat%det_sed_remin, &
        wombat%det_sed_aerob, &
        wombat%det_sed_denit, &
        wombat%det_sed_burial, &
        wombat%det_btm, &
        wombat%fbury, &
        wombat%ffebury, &
        wombat%fdenit, &
        wombat%detfe_sed_remin, &
        wombat%detfe_sed_burial, &
        wombat%detfe_btm, &
        wombat%detw_btm, &
        wombat%caco3_sed_remin, &
        wombat%caco3_sed_burial, &
        wombat%caco3_btm, &
        wombat%zw, &
        wombat%zm)

    deallocate( &
        wombat%zeuphot, &
        wombat%seddep, &
        wombat%sedmask, &
        wombat%sedtemp, &
        wombat%sedsalt, &
        wombat%sedno3, &
        wombat%sedo2, &
        wombat%seddic, &
        wombat%sedalk, &
        wombat%sedhtotal, &
        wombat%sedco3, &
        wombat%sedomega_cal)

  end subroutine user_deallocate_arrays

end module generic_WOMBATlite
