!-----------------------------------------------------------------------
!
!                       PRIMARY DEVELOPERS
!
! <CONTACT EMAIL="Pearse.Buchanan@csiro.au"> Pearse Buchanan
! </CONTACT>
!
! <CONTACT EMAIL="Dougal.Squire@anu.edu.au"> Dougie Squire
! </CONTACT>
!
!
!                        OTHER CONTACTS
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
!  This module contains the generic version of WOMBATmid.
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
!  This is the "mid" version of WOMBAT which includes two classes each of
!  phytoplankton, zooplankton, and sinking particulate organics, with one
!  dissolved organic matter pool. Nutrients are nitrate (NO3), ammonium (NH4),
!  dissolved iron (Fe), and silicic acid (SIL). Dissolved organic matter (DOC)
!  is produced by hydrolysis of particulates. Other tracers are dissolved
!  inorganic carbon (DIC), calcium carbonate (CaCO3), alkalinity (ALK), and
!  oxygen (O2). Varying Fe quotas exist in phytoplankton, zooplankton and
!  particulate organic matter. Fe is additionally routed to small and large
!  authigenic particle pools (sAFe and lAFe) via the "colloidal shunt". C:N
!  ratios are fixed in all organic pool. Si is carried through micro-
!  phytoplankton, large particulate organic matter and, like for carbon and
!  Fe, is deposited into a sediment pool. Gas exchange follows MOCSY protocols.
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
! <NAMELIST NAME="generic_wombatmid_nml">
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
!   If true, do nitrogen fixation
!  </DATA>
!
!  <DATA NAME="do_anammox" TYPE="logical">
!   If true, do anammox
!  </DATA>
!
!  <DATA NAME="do_benthic_denitrification" TYPE="logical">
!   If true, do benthic denitrification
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
!  <DATA NAME="do_viscous_sinking" TYPE="logical">
!   If true, do computation of dynamic viscosity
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
!  <DATA NAME="do_check_si_conserve" TYPE="logical">
!   If true, check that the ecosystem model conserves silicon
!  </DATA>
!
!  <DATA NAME="do_check_fe_conserve" TYPE="logical">
!   If true, check that the ecosystem model conserves iron
!  </DATA>
!
! </NAMELIST>
!
!-----------------------------------------------------------------------

module generic_WOMBATmid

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

  character(len=fm_string_len), parameter :: mod_name     = 'generic_WOMBATmid'
  character(len=fm_string_len), parameter :: package_name = 'generic_wombatmid'

  public do_generic_WOMBATmid
  public generic_WOMBATmid_register
  public generic_WOMBATmid_init
  public generic_WOMBATmid_register_diag
  public generic_WOMBATmid_update_from_coupler
  public generic_WOMBATmid_update_from_source
  public generic_WOMBATmid_update_from_bottom
  public generic_WOMBATmid_set_boundary_values
  public generic_WOMBATmid_end

  ! The following variable for using this module is overwritten by
  ! generic_tracer_nml namelist
  logical, save :: do_generic_WOMBATmid = .false.

  real, parameter :: missing_value1 = -1.0e+10

  !=======================================================================
  ! Namelist Options
  !=======================================================================
  character(len=10) :: co2_calc  = 'mocsy' ! other option is 'ocmip2'
  logical :: do_caco3_dynamics          = .true.  ! do dynamic CaCO3 precipitation, dissolution and ballasting?
  logical :: do_colloidal_shunt         = .true.  ! do colloidal shunt and coagulation to authigenic pools?
  logical :: do_two_ligands             = .false. ! do two ligands (one strong, one weak) for iron complexation?
  logical :: do_burial                  = .true. ! permanently bury organics and CaCO3 in sediments?
  logical :: do_nitrogen_fixation       = .true.  ! N cycle has nitrogen fixation?
  logical :: do_anammox                 = .true.  ! N cycle has anammox?
  logical :: do_benthic_denitrification = .true.  ! N cycle has N loss in sediments?
  logical :: do_tracer_dicp             = .false. ! Enable preformed dissolved inorganic carbon tracer, dicp?
  logical :: do_tracer_dicr             = .false. ! Enable remineralized dissolved inorganic carbon tracer, dicr?
  logical :: do_viscous_sinking         = .true.  ! Rubey's formula uses a non-constant dynamic viscosity?
  logical :: do_check_n_conserve        = .false. ! check that the N fluxes balance in the ecosystem
  logical :: do_check_c_conserve        = .false. ! check that the C fluxes balance in the ecosystem
  logical :: do_check_si_conserve       = .false. ! check that the Si fluxes balance in the ecosystem
  logical :: do_check_fe_conserve       = .false. ! check that the Fe fluxes balance in the ecosystem

  namelist /generic_wombatmid_nml/ co2_calc, do_caco3_dynamics, do_colloidal_shunt, do_two_ligands, do_burial, &
                                   do_nitrogen_fixation, do_anammox, do_benthic_denitrification, &
                                   do_tracer_dicp, do_tracer_dicr, do_viscous_sinking, &
                                   do_check_n_conserve, do_check_c_conserve, do_check_si_conserve, do_check_fe_conserve

  !=======================================================================
  ! This type contains all the parameters and arrays used in this module
  !=======================================================================
  type generic_WOMBATmid_type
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
        alphabio_phy, &
        abioa_phy, &
        bbioa_phy, &
        alphabio_dia, &
        alphabio_tri, &
        abioa_dia, &
        bbioa_dia, &
        bbioh, &
        phykn, &
        phykf, &
        phykminscale, &
        phyallomexp, &
        phyprefnh4, &
        phyminqc, &
        phymaxqc, &
        phytauqc, &
        phyoptqf, &
        phymaxqf, &
        phylmor, &
        phyqmor, &
        diakn, &
        diakf, &
        diaks, &
        diakminscale, &
        diaallomexp, &
        diaprefnh4, &
        diaminqc, &
        diamaxqc, &
        diatauqc, &
        diaoptqf, &
        diamaxqf, &
        diaminqs, &
        diaoptqs, &
        diamaxqs, &
        diaVmaxs, &
        dialmor, &
        diaqmor, &
        overflow, &
        trikf, &
        trichlc, &
        trin2c, &
        phybiot, &
        diabiot, &
        zooCingest, &
        zooCassim, &
        zooFeingest, &
        zooFeassim, &
        zooexcrdom, &
        zooo2efold, &
        zoogmax, &
        zooepsphy, &
        zooepsdia, &
        zooepssdet, &
        zprefphy, &
        zprefdia, &
        zprefsdet, &
        zoolmor, &
        zooqmor, &
        mesCingest, &
        mesCassim, &
        mesFeingest, &
        mesFeassim, &
        mesexcrdom, &
        meso2efold, &
        fgutdiss, &
        mesgmax, &
        mesepsphy, &
        mesepsdia, &
        mesepssdet, &
        mesepsldet, &
        mesepszoo, &
        mprefphy, &
        mprefdia, &
        mprefsdet, &
        mprefldet, &
        mprefzoo, &
        meslmor, &
        mesqmor, &
        zoopreyswitch, &
        mespreyswitch, &
        detqrem, &
        docqrem, &
        sdetphi, &
        ldetphi, &
        phyrad0, &
        diarad0, &
        zoorad0, &
        mesrad0, &
        detrho, &
        caco3rho, &
        bsirho, &
        caco3lrem, &
        f_inorg, &
        pic2pocmax, &
        disscal, &
        dissara, &
        dissdet, &
        ligW, &
        ligS, &
        dfefloor, &
        fecolminfrac, &
        kscav_dfe, &
        kcoag_dfe, &
        kagg_col, &
        kagg_kcol, &
        ksafe_dfe, &
        klafe_dfe, &
        wsafe, &
        wlafe, &
        biodocbase, &
        bsi_alpha, &
        bsi_fbac, &
        bsi_kbac, &
        aoa_knh4, &
        aoa_poxy, &
        aoa_ynh4, &
        aoa_yoxy, &
        aox_kn, &
        aox_mumax, &
        bottom_thickness, &
        detlrem_sed, &
        detfelrem_sed, &
        caco3lrem_sed, &
        omegamax_sed, &
        caco3rem_sedexp, &
        detsedimentmax, &
        detfesedimentmax, &
        detsisedimentmax, &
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
        no3_global, &
        nh4_global

    character(len=fm_string_len) :: ice_restart_file
    character(len=fm_string_len) :: ocean_restart_file
    character(len=fm_string_len) :: IC_file

    !-----------------------------------------------------------------------
    ! Arrays for surface gas fluxes
    !-----------------------------------------------------------------------
    real, dimension(:,:), allocatable :: &
        htotallo, htotalhi,  &
        co2_csurf, co2_alpha, co2_sc_no, pco2_csurf, &
        o2_csurf, o2_alpha, o2_sc_no, &
        no3_vstf, nh4_vstf, dic_vstf, alk_vstf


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
        b_doc, &
        b_no3, &
        b_nh4, &
        b_sil, &
        b_o2, &
        b_fe, &
        npp2d, &
        rpp2d, &
        zsp2d, &
        sdet_btm, &
        sdetfe_btm, &
        ldet_btm, &
        ldetfe_btm, &
        ldetsi_btm, &
        caco3_btm, &
        safe_btm, &
        lafe_btm, &
        det_sed_remin, &
        det_sed_hydrol, &
        det_sed_denit, &
        det_sed_burial, &
        detfe_sed_remin, &
        detfe_sed_burial, &
        detsi_sed_remin, &
        detsi_sed_burial, &
        caco3_sed_remin, &
        caco3_sed_burial, &
        safe_burial, &
        lafe_burial, &
        fbury, &
        ffebury, &
        fdenit, &
        zeuphot, &
        sdet_radius, &
        ldet_radius, &
        seddep, &
        sedmask, &
        sedtemp, &
        sedsalt, &
        sedno3, &
        sednh4, &
        sedsil, &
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
        rpp3d, &
        zsp3d, &
        phy_mumax, &
        phy_mu, &
        pchl_mu, &
        phy_kni, &
        phy_kfe, &
        phy_lpar, &
        phy_lnit, &
        phy_lnh4, &
        phy_lno3, &
        phy_lfer, &
        phy_dfeupt, &
        dia_mumax, &
        dia_mu, &
        dchl_mu, &
        dia_kni, &
        dia_kfe, &
        dia_ksi, &
        dia_lpar, &
        dia_lnit, &
        dia_lnh4, &
        dia_lno3, &
        dia_lfer, &
        dia_lsil, &
        dia_dfeupt, &
        dia_silupt, &
        tri_mumax, &
        tri_lfer, &
        tri_lpar, &
        sileqc, &
        disssi, &
        bsidiss, &
        feIII, &
        felig, &
        ligK, &
        fecol, &
        fescasafe, &
        fescalafe, &
        fecoag2safe, &
        fecoag2lafe, &
        safediss, &
        lafediss, &
        fesources, &
        fefloorsrc, &
        fesinks, &
        phy_feupreg, &
        phy_fedoreg, &
        phygrow, &
        phydoc, &
        phymorl, &
        phymorq, &
        dia_feupreg, &
        dia_fedoreg, &
        dia_sidoreg, &
        diagrow, &
        diadoc, &
        diamorl, &
        diamorq, &
        zooeps, &
        zooprefphy, &
        zooprefdia, &
        zooprefsdet, &
        zoograzphy, &
        zoograzdia, &
        zoograzsdet, &
        zoomorl, &
        zoomorq, &
        zooassiphy, &
        zooassidia, &
        zooassisdet, &
        zooexcrphy, &
        zooexcrdia, &
        zooexcrsdet, &
        zooegesphy, &
        zooegesdia, &
        zooegessdet, &
        meseps, &
        mesprefphy, &
        mesprefdia, &
        mesprefsdet, &
        mesprefldet, &
        mesprefzoo, &
        mesgrazphy, &
        mesgrazdia, &
        mesgrazsdet, &
        mesgrazldet, &
        mesgrazzoo, &
        mesmorl, &
        mesmorq, &
        mesassiphy, &
        mesassidia, &
        mesassisdet, &
        mesassildet, &
        mesassizoo, &
        mesexcrphy, &
        mesexcrdia, &
        mesexcrsdet, &
        mesexcrldet, &
        mesexcrzoo, &
        mesegesphy, &
        mesegesdia, &
        mesegessdet, &
        mesegesldet, &
        mesegeszoo, &
        reminrpoc, &
        reminrdoc, &
        ldetremi, &
        sdetremi, &
        ldetferemi, &
        sdetferemi, &
        docremi, &
        pic2poc, &
        sdet_density, &
        ldet_density, &
        dissratcal, &
        dissratara, &
        dissratpoc, &
        caldiss, &
        aradiss, &
        pocdiss, &
        zoodiss, &
        mesdiss, &
        aoa_loxy, &
        aoa_lnh4, &
        aoa_mu, &
        aox_lnh4, &
        aox_mu, &
        nitrfix, &
        ammox, &
        anammox, &
        dynvis_sw, &
        zw, &
        zm

    real, dimension(:,:,:,:), pointer :: &
        p_o2, &
        p_sil, &
        p_nh4, &
        p_no3, &
        p_alk, &
        p_dic, &
        p_dicr, &
        p_phy, &
        p_dia, &
        p_pchl, &
        p_dchl, &
        p_phyfe, &
        p_diafe, &
        p_diasi, &
        p_zoo, &
        p_zoofe, &
        p_mes, &
        p_mesfe, &
        p_sdet, &
        p_sdetfe, &
        p_ldet, &
        p_ldetfe, &
        p_ldetsi, &
        p_doc, &
        p_caco3, &
        p_fe, &
        p_safe, &
        p_lafe


    real, dimension(:,:,:), pointer :: &
        p_det_sediment, &
        p_detfe_sediment, &
        p_detsi_sediment, &
        p_caco3_sediment

    real, dimension(:,:,:), pointer :: &
        p_wsdet, &
        p_wsdetfe, &
        p_wldet, &
        p_wldetfe, &
        p_wldetsi, &
        p_wcaco3, &
        p_wsafe, &
        p_wlafe

    real, dimension(:,:), pointer :: &
        p_no3_stf, &
        p_nh4_stf, &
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
        id_nh4_vstf = -1, &
        id_dic_vstf = -1, &
        id_dicp_vstf = -1, &
        id_alk_vstf = -1, &
        id_dynvis_sw = -1, &
        id_radbio = -1, &
        id_radmid = -1, &
        id_radmld = -1, &
        id_phy_kni = -1, &
        id_phy_kfe = -1, &
        id_phy_lpar = -1, &
        id_phy_lnit = -1, &
        id_phy_lnh4 = -1, &
        id_phy_lno3 = -1, &
        id_phy_lfer = -1, &
        id_phy_dfeupt = -1, &
        id_dia_kni = -1, &
        id_dia_kfe = -1, &
        id_dia_ksi = -1, &
        id_dia_lpar = -1, &
        id_dia_lnit = -1, &
        id_dia_lnh4 = -1, &
        id_dia_lno3 = -1, &
        id_dia_lfer = -1, &
        id_dia_lsil = -1, &
        id_dia_dfeupt = -1, &
        id_dia_silupt = -1, &
        id_tri_mumax = -1, &
        id_tri_lfer = -1, &
        id_tri_lpar = -1, &
        id_sileqc = -1, &
        id_disssi = -1, &
        id_bsidiss = -1, &
        id_feIII = -1, &
        id_felig = -1, &
        id_ligK = -1, &
        id_fecol = -1, &
        id_fescasafe = -1, &
        id_fescalafe = -1, &
        id_fecoag2safe = -1, &
        id_fecoag2lafe = -1, &
        id_safediss = -1, &
        id_lafediss = -1, &
        id_fesources = -1, &
        id_fefloorsrc = -1, &
        id_fesinks = -1, &
        id_phy_feupreg = -1, &
        id_phy_fedoreg = -1, &
        id_phygrow = -1, &
        id_phydoc = -1, &
        id_phymorl = -1, &
        id_phymorq = -1, &
        id_dia_feupreg = -1, &
        id_dia_fedoreg = -1, &
        id_dia_sidoreg = -1, &
        id_diagrow = -1, &
        id_diadoc = -1, &
        id_diamorl = -1, &
        id_diamorq = -1, &
        id_zooeps = -1, &
        id_zooprefphy = -1, &
        id_zooprefdia = -1, &
        id_zooprefsdet = -1, &
        id_zoograzphy = -1, &
        id_zoograzdia = -1, &
        id_zoograzsdet = -1, &
        id_zoomorl = -1, &
        id_zoomorq = -1, &
        id_zooassiphy = -1, &
        id_zooassidia = -1, &
        id_zooassisdet = -1, &
        id_zooexcrphy = -1, &
        id_zooexcrdia = -1, &
        id_zooexcrsdet = -1, &
        id_zooegesphy = -1, &
        id_zooegesdia = -1, &
        id_zooegessdet = -1, &
        id_meseps = -1, &
        id_mesprefphy = -1, &
        id_mesprefdia = -1, &
        id_mesprefsdet = -1, &
        id_mesprefldet = -1, &
        id_mesprefzoo = -1, &
        id_mesgrazphy = -1, &
        id_mesgrazdia = -1, &
        id_mesgrazsdet = -1, &
        id_mesgrazldet = -1, &
        id_mesgrazzoo = -1, &
        id_mesmorl = -1, &
        id_mesmorq = -1, &
        id_mesassiphy = -1, &
        id_mesassidia = -1, &
        id_mesassisdet = -1, &
        id_mesassildet = -1, &
        id_mesassizoo = -1, &
        id_mesexcrphy = -1, &
        id_mesexcrdia = -1, &
        id_mesexcrsdet = -1, &
        id_mesexcrldet = -1, &
        id_mesexcrzoo = -1, &
        id_mesegesphy = -1, &
        id_mesegesdia = -1, &
        id_mesegessdet = -1, &
        id_mesegesldet = -1, &
        id_mesegeszoo = -1, &
        id_reminrpoc = -1, &
        id_reminrdoc = -1, &
        id_ldetremi = -1, &
        id_sdetremi = -1, &
        id_ldetferemi = -1, &
        id_sdetferemi = -1, &
        id_docremi = -1, &
        id_pic2poc = -1, &
        id_dissratcal = -1, &
        id_dissratara = -1, &
        id_dissratpoc = -1, &
        id_caldiss = -1, &
        id_aradiss = -1, &
        id_pocdiss = -1, &
        id_zoodiss = -1, &
        id_mesdiss = -1, &
        id_aoa_loxy = -1, &
        id_aoa_lnh4 = -1, &
        id_aoa_mu = -1, &
        id_aox_lnh4 = -1, &
        id_aox_mu = -1, &
        id_nitrfix = -1, &
        id_ammox = -1, &
        id_anammox = -1, &
        id_phy_mumax = -1, &
        id_phy_mu = -1, &
        id_pchl_mu = -1, &
        id_dia_mumax = -1, &
        id_dia_mu = -1, &
        id_dchl_mu = -1, &
        id_npp3d = -1, &
        id_rpp3d = -1, &
        id_zsp3d = -1, &
        id_npp2d = -1, &
        id_rpp2d = -1, &
        id_zsp2d = -1, &
        id_det_sed_remin = -1, &
        id_det_sed_depst = -1, &
        id_det_sed_denit = -1, &
        id_det_sed_hydrol = -1, &
        id_det_sed_burial = -1, &
        id_fbury = -1, &
        id_ffebury = -1, &
        id_fdenit = -1, &
        id_detfe_sed_remin = -1, &
        id_detfe_sed_depst = -1, &
        id_detfe_sed_burial = -1, &
        id_detsi_sed_remin = -1, &
        id_detsi_sed_depst = -1, &
        id_detsi_sed_burial = -1, &
        id_caco3_sed_remin = -1, &
        id_caco3_sed_depst = -1, &
        id_caco3_sed_burial = -1, &
        id_safe_burial = -1, &
        id_lafe_burial = -1, &
        id_zeuphot = -1, &
        id_sdet_radius = -1, &
        id_ldet_radius = -1, &
        id_sdet_density = -1, &
        id_ldet_density = -1, &
        id_seddep = -1, &
        id_sedmask = -1, &
        id_sedtemp = -1, &
        id_sedsalt = -1, &
        id_sedno3 = -1, &
        id_sednh4 = -1, &
        id_sedsil = -1, &
        id_sedo2 = -1, &
        id_seddic = -1, &
        id_sedalk = -1, &
        id_sedhtotal = -1, &
        id_sedco3 = -1, &
        id_sedomega_cal = -1

  end type generic_WOMBATmid_type

  type(generic_WOMBATmid_type), save :: wombat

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
  ! <SUBROUTINE NAME="generic_WOMBATmid_register">
  !  <OVERVIEW>
  !   Register the generic WOMBATmid module
  !  </OVERVIEW>
  !
  !  <DESCRIPTION>
  !   This subroutine reads and checks the WOMBATmid namelist and adds all
  !   WOMBATmid tracers via subroutine user_add_tracers()
  !  </DESCRIPTION>
  !
  !  <TEMPLATE>
  !   call generic_WOMBATmid_register(tracer_list, force_update_fluxes)
  !  </TEMPLATE>
  !
  !  <IN NAME="tracer_list" TYPE="type(g_tracer_type), pointer">
  !   Pointer to the head of generic tracer list.
  !  </IN>
  ! </SUBROUTINE>
  !
  subroutine generic_WOMBATmid_register(tracer_list)
    type(g_tracer_type), pointer, intent(in) :: tracer_list

    integer                                 :: ierr
    integer                                 :: io_status
    integer                                 :: stdoutunit, stdlogunit
    character(len=fm_string_len), parameter :: sub_name = 'generic_WOMBATmid_register'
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

    read (input_nml_file, nml=generic_wombatmid_nml, iostat=io_status)
    ierr = check_nml_error(io_status, 'generic_wombatmid_nml')

    write (stdoutunit,'(/)')
    write (stdoutunit, generic_wombatmid_nml)
    write (stdlogunit, generic_wombatmid_nml)

    if (trim(co2_calc) == 'ocmip2') then
      write (stdoutunit,*) trim(note_header), 'Using FMS OCMIP2 CO2 routine'
    else if (trim(co2_calc) == 'mocsy') then
      write (stdoutunit,*) trim(note_header), 'Using Mocsy CO2 routine'
    else
      call mpp_error(FATAL,"Unknown co2_calc option specified in generic_wombatmid_nml")
    endif

    if (do_caco3_dynamics) then
      write (stdoutunit,*) trim(note_header), &
          'Doing dynamic CaCO3 precipitation and dissolution'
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

    if (do_nitrogen_fixation .or. do_anammox .or. do_benthic_denitrification) then
      write (stdoutunit,*) trim(note_header), &
          'Nitrogen cycle has one or more of the following: &
           nitrogen fixation, anammox, water column denitrification, benthic denitrification'
      if (do_check_n_conserve) then
        call mpp_error(FATAL, "do_check_n_conserve = .true. is going to fail because the N cycle is open")
      endif
    endif

    if (do_nitrogen_fixation) then
      write (stdoutunit,*) trim(note_header), &
          'Doing nitrogen fixation'
    endif

    if (do_anammox) then
      write (stdoutunit,*) trim(note_header), &
          'Doing anammox'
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

    if (do_viscous_sinking) then
      write (stdoutunit,*) trim(note_header), &
          'Doing dynamic viscosity calculation for input to sinking scheme'
    endif

    if (do_check_n_conserve) then
      write (stdoutunit,*) trim(note_header), &
          'Checking that the ecosystem model conserves nitrogen'
    endif

    if (do_check_c_conserve) then
      write (stdoutunit,*) trim(note_header), &
          'Checking that the ecosystem model conserves carbon'
    endif

    if (do_check_si_conserve) then
      write (stdoutunit,*) trim(note_header), &
          'Checking that the ecosystem model conserves silicon'
    endif

    if (do_check_fe_conserve) then
      write (stdoutunit,*) trim(note_header), &
          'Checking that the ecosystem model conserves iron'
    endif

    ! Specify all prognostic and diagnostic tracers of this modules.
    call user_add_tracers(tracer_list)

  end subroutine generic_WOMBATmid_register

  !#######################################################################
  !
  ! <SUBROUTINE NAME="generic_WOMBATmid_init">
  !  <OVERVIEW>
  !   Initialize the generic WOMBATmid module
  !  </OVERVIEW>
  !
  !  <DESCRIPTION>
  !   This subroutine: adds all the WOMBATmid tracers to the list of
  !   generic tracers passed to it via utility subroutine g_tracer_add();
  !   adds all the parameters used by this module via utility subroutine
  !   g_tracer_add_param(); and allocates all work arrays used in the
  !   module.
  !  </DESCRIPTION>
  !
  !  <TEMPLATE>
  !   call generic_WOMBATmid_init(tracer_list, force_update_fluxes)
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
  subroutine generic_WOMBATmid_init(tracer_list, force_update_fluxes)
    type(g_tracer_type), pointer, intent(in) :: tracer_list
    logical, intent(in)                      :: force_update_fluxes

    character(len=fm_string_len), parameter :: sub_name = 'generic_WOMBATmid_init'

    wombat%force_update_fluxes = force_update_fluxes

    call write_version_number( version, tagname )

    ! Specify and initialize all parameters used by this package
    call user_add_params

    ! Allocate all the private work arrays used by this module.
    call user_allocate_arrays

  end subroutine generic_WOMBATmid_init

  !#######################################################################
  !
  ! <SUBROUTINE NAME="generic_WOMBATmid_register_diag">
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
  !   call generic_WOMBATmid_register_diag(diag_list)
  !  </TEMPLATE>
  !
  !  <IN NAME="g_diag_type" TYPE="type(g_diag_type), pointer">
  !   Pointer to the head of generic diag list. Currently, this is not
  !   actually used.
  !  </IN>
  ! </SUBROUTINE>
  !
  subroutine generic_WOMBATmid_register_diag(diag_list)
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
        'nh4_vstf', 'Virtual flux of ammonium into ocean due to salinity restoring/correction', &
        'h', '1', 's', 'mol/m^2/s', 'f')
    wombat%id_nh4_vstf = register_diag_field(package_name, vardesc_temp%name, axes(1:2), &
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
        'dynvis_sw', 'Seawater dynamic viscosity',  'h', 'L', 's', 'kg/m/s', 'f')
    wombat%id_dynvis_sw = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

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
        'det_sed_depst', 'Rate of deposition of detritus to sediment at base of water column', &
        'h', '1', 's', 'molC/m^2/s', 'f')
    wombat%id_det_sed_depst = register_diag_field(package_name, vardesc_temp%name, axes(1:2), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'det_sed_hydrol', 'Rate of hydrolysis of detritus to DOC in accumulated sediment', &
        'h', '1', 's', 'molC/m^2/s', 'f')
    wombat%id_det_sed_hydrol = register_diag_field(package_name, vardesc_temp%name, axes(1:2), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'det_sed_denit', 'Rate of denitrification (consuming NO3) in accumulated sediment', &
        'h', '1', 's', 'molN/m^2/s', 'f')
    wombat%id_det_sed_denit = register_diag_field(package_name, vardesc_temp%name, axes(1:2), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'det_sed_burial', 'Rate of permanent burial of detritus in sediment', &
        'h', '1', 's', 'molC/m^2/s', 'f')
    wombat%id_det_sed_burial = register_diag_field(package_name, vardesc_temp%name, axes(1:2), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'fbury', 'Fraction of deposited detritus permanently buried beneath sediment', &
        'h', '1', 's', '[0-1]', 'f')
    wombat%id_fbury = register_diag_field(package_name, vardesc_temp%name, axes(1:2), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'ffebury', 'Fraction of deposited detrital iron permanently buried beneath sediment', &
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
        'h', '1', 's', 'molFe/m^2/s', 'f')
    wombat%id_detfe_sed_remin = register_diag_field(package_name, vardesc_temp%name, axes(1:2), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'detfe_sed_depst', 'Rate of deposition of detrital iron to sediment at base of water column', &
        'h', '1', 's', 'molFe/m^2/s', 'f')
    wombat%id_detfe_sed_depst = register_diag_field(package_name, vardesc_temp%name, axes(1:2), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'detfe_sed_burial', 'Rate of permanent burial of detrital iron in sediment', &
        'h', '1', 's', 'molFe/m^2/s', 'f')
    wombat%id_detfe_sed_burial = register_diag_field(package_name, vardesc_temp%name, axes(1:2), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'detsi_sed_remin', 'Rate of remineralisation of detrital silicon in accumulated sediment', &
        'h', '1', 's', 'molSi/m^2/s', 'f')
    wombat%id_detsi_sed_remin = register_diag_field(package_name, vardesc_temp%name, axes(1:2), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'detsi_sed_depst', 'Rate of deposition of detrital silicon to sediment at base of water column', &
        'h', '1', 's', 'molSi/m^2/s', 'f')
    wombat%id_detsi_sed_depst = register_diag_field(package_name, vardesc_temp%name, axes(1:2), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'detsi_sed_burial', 'Rate of permanent burial of detrital silicon in sediment', &
        'h', '1', 's', 'molSi/m^2/s', 'f')
    wombat%id_detsi_sed_burial = register_diag_field(package_name, vardesc_temp%name, axes(1:2), &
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
        'caco3_sed_burial', 'Rate of permanent burial of CaCO3 in sediment', &
        'h', '1', 's', 'mol/m^2/s', 'f')
    wombat%id_caco3_sed_burial = register_diag_field(package_name, vardesc_temp%name, axes(1:2), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'safe_burial', 'Rate of permanent burial of small authigenic iron in sediment', &
        'h', '1', 's', 'molFe/m^2/s', 'f')
    wombat%id_safe_burial = register_diag_field(package_name, vardesc_temp%name, axes(1:2), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'lafe_burial', 'Rate of permanent burial of large authigenic iron in sediment', &
        'h', '1', 's', 'molFe/m^2/s', 'f')
    wombat%id_lafe_burial = register_diag_field(package_name, vardesc_temp%name, axes(1:2), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'npp3d', 'Net primary productivity', 'h', 'L', 's', 'mol/kg/s', 'f')
    wombat%id_npp3d = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'rpp3d', 'Regenerated phytoplankton production', 'h', 'L', 's', 'mol/kg/s', 'f')
    wombat%id_rpp3d = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'zsp3d', 'Gross zooplankton production', 'h', 'L', 's', 'mol/kg/s', 'f')
    wombat%id_zsp3d = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'npp2d', 'Vertically integrated net primary productivity', 'h', '1', 's', 'mol/m^2/s', 'f')
    wombat%id_npp2d = register_diag_field(package_name, vardesc_temp%name, axes(1:2), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'rpp2d', 'Vertically integrated regenerated primary productivity', 'h', '1', 's', 'mol/m^2/s', 'f')
    wombat%id_rpp2d = register_diag_field(package_name, vardesc_temp%name, axes(1:2), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'zsp2d', 'Vertically integrated zooplankton secondary productivity', 'h', '1', 's', 'mol/m^2/s', 'f')
    wombat%id_zsp2d = register_diag_field(package_name, vardesc_temp%name, axes(1:2), &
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
        'phy_lnh4', 'Limitation of phytoplankton by ammonium', 'h', 'L', 's', '[0-1]', 'f')
    wombat%id_phy_lnh4 = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'phy_lno3', 'Limitation of phytoplankton by nitrate', 'h', 'L', 's', '[0-1]', 'f')
    wombat%id_phy_lno3 = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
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
        'dia_mumax', 'Maximum growth rate of microphytoplankton', 'h', 'L', 's', '/s', 'f')
    wombat%id_dia_mumax = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'dia_mu', 'Realised growth rate of microphytoplankton', 'h', 'L', 's', '/s', 'f')
    wombat%id_dia_mu = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'dchl_mu', 'Realised growth rate of microphytoplankton chlorophyll', 'h', 'L', 's', 'mol/kg/s', 'f')
    wombat%id_dchl_mu = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'dia_lpar', 'Limitation of microphytoplankton by light', 'h', 'L', 's', '[0-1]', 'f')
    wombat%id_dia_lpar = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'dia_kni', 'Half-saturation coefficient of nitrogen uptake by microphytoplankton', 'h', 'L', 's', 'mmol/m3', 'f')
    wombat%id_dia_kni = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'dia_kfe', 'Half-saturation coefficient of iron uptake by microphytoplankton', 'h', 'L', 's', 'umol/m3', 'f')
    wombat%id_dia_kfe = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'dia_ksi', 'Half-saturation coefficient of silicic acid uptake by microphytoplankton', 'h', 'L', 's', 'mmol/m3', 'f')
    wombat%id_dia_ksi = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'dia_lnit', 'Limitation of microphytoplankton by nitrogen', 'h', 'L', 's', '[0-1]', 'f')
    wombat%id_dia_lnit = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'dia_lnh4', 'Limitation of microphytoplankton by ammonium', 'h', 'L', 's', '[0-1]', 'f')
    wombat%id_dia_lnh4 = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'dia_lno3', 'Limitation of microphytoplankton by nitrate', 'h', 'L', 's', '[0-1]', 'f')
    wombat%id_dia_lno3 = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'dia_lfer', 'Limitation of microphytoplankton by iron', 'h', 'L', 's', '[0-1]', 'f')
    wombat%id_dia_lfer = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'dia_lsil', 'Limitation of microphytoplankton by silicic acid', 'h', 'L', 's', '[0-1]', 'f')
    wombat%id_dia_lsil = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'dia_dfeupt', 'Uptake of dFe by microphytoplankton', 'h', 'L', 's', 'mol/kg/s', 'f')
    wombat%id_dia_dfeupt = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'dia_silupt', 'Uptake of silicic acid by microphytoplankton', 'h', 'L', 's', 'mol/kg/s', 'f')
    wombat%id_dia_silupt = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'tri_lfer', 'Limitation of trichodesmium by iron', 'h', 'L', 's', '[0-1]', 'f')
    wombat%id_tri_lfer = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'tri_lpar', 'Limitation of trichodesmium by light', 'h', 'L', 's', '[0-1]', 'f')
    wombat%id_tri_lpar = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'tri_mumax', 'Trichodesmium temperature-dependent maximum growth rate', 'h', 'L', 's', '/s', 'f')
    wombat%id_tri_mumax = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'sileqc', 'equilibrium concentration of silicic acid', 'h', 'L', 's', 'molSi/kg', 'f')
    wombat%id_sileqc = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'disssi', 'dissolution rate of biogenic silica', 'h', 'L', 's', '/s', 'f')
    wombat%id_disssi = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'bsidiss', 'dissolution of biogenic silica', 'h', 'L', 's', 'molSi/kg/s', 'f')
    wombat%id_bsidiss = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'feIII', 'free iron (Fe3+)', 'h', 'L', 's', 'molFe/kg', 'f')
    wombat%id_feIII = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'felig', 'ligand-bound dissolved iron', 'h', 'L', 's', 'molFe/kg', 'f')
    wombat%id_felig = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'ligK', 'Ligand stability constant', 'h', 'L', 's', 'L/mol', 'f')
    wombat%id_ligK = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'fecol', 'Colloidal dissolved iron', 'h', 'L', 's', 'molFe/kg', 'f')
    wombat%id_fecol = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'fescasafe', 'Scavenging of free Fe onto authigenic particles due to smaller organics', 'h', 'L', 's', 'molFe/kg/s', 'f')
    wombat%id_fescasafe = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'fescalafe', 'Scavenging of free Fe onto authigenic particles due to larger organics', 'h', 'L', 's', 'molFe/kg/s', 'f')
    wombat%id_fescalafe = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'fecoag2safe', 'Coagulation of colloidal dFe onto small authigenic particles', 'h', 'L', 's', 'molFe/kg/s', 'f')
    wombat%id_fecoag2safe = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'fecoag2lafe', 'Coagulation of colloidal dFe onto large authigenic particles', 'h', 'L', 's', 'molFe/kg/s', 'f')
    wombat%id_fecoag2lafe = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'safediss', 'Dissolution of small colloidal authigenic Fe particles', 'h', 'L', 's', 'molFe/kg/s', 'f')
    wombat%id_safediss = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'lafediss', 'Dissolution of large colloidal authigenic Fe particles', 'h', 'L', 's', 'molFe/kg/s', 'f')
    wombat%id_lafediss = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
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
        'phydoc', 'Overflow exudation of DOC by phytoplankton', 'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_phydoc = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'phymorl', 'Linear mortality of phytoplankton', 'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_phymorl = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'phymorq', 'Quadratic (density-dependent) mortality of phytoplankton', 'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_phymorq = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'dia_feupreg', 'Factor up regulation of dFe uptake by microphytoplankton', 'h', 'L', 's', ' ', 'f')
    wombat%id_dia_feupreg = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
      'dia_fedoreg', 'Factor down regulation of dFe uptake by microphytoplankton', 'h', 'L', 's', ' ', 'f')
    wombat%id_dia_fedoreg = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
      'dia_sidoreg', 'Factor down regulation of silicic acid uptake by microphytoplankton', 'h', 'L', 's', ' ', 'f')
    wombat%id_dia_sidoreg = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'diagrow', 'Growth of microphytoplankton', 'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_diagrow = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'diadoc', 'Overflow exudation of DOC by microphytoplankton', 'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_diadoc = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'diamorl', 'Linear mortality of microphytoplankton', 'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_diamorl = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'diamorq', 'Quadratic (density-dependent) mortality of microphytoplankton', 'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_diamorq = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'zooeps', 'Zooplankton community-wide prey capture rate coefficient', 'h', 'L', 's', 'm^6/mmolC^2/s', 'f')
    wombat%id_zooeps = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'zooprefphy', 'Grazing dietary fraction of zooplankton on phytoplankton', 'h', 'L', 's', '[0-1]', 'f')
    wombat%id_zooprefphy = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'zooprefdia', 'Grazing dietary fraction of zooplankton on microphytoplankton', 'h', 'L', 's', '[0-1]', 'f')
    wombat%id_zooprefdia = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'zooprefsdet', 'Grazing dietary fraction of zooplankton on small detritus', 'h', 'L', 's', '[0-1]', 'f')
    wombat%id_zooprefsdet = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'zoograzphy', 'Grazing rate of zooplankton on phytoplankton', 'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_zoograzphy = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'zoograzdia', 'Grazing rate of zooplankton on microphytoplankton', 'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_zoograzdia = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'zoograzsdet', 'Grazing rate of zooplankton on small detritus', 'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_zoograzsdet = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'zoomorl', 'Linear mortality of zooplankton', 'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_zoomorl = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'zoomorq', 'Quadratic (density-dependent) mortality of zooplankton', 'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_zoomorq = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'zooassiphy', 'Assimilation into biomass of microzooplankton feeding on nanophytoplankton', &
        'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_zooassiphy = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'zooassidia', 'Assimilation into biomass of microzooplankton feeding on microphytoplankton', &
        'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_zooassidia = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'zooassisdet', 'Assimilation into biomass of microzooplankton feeding on small detritus', &
        'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_zooassisdet = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'zooexcrphy', 'Excretion rate of zooplankton eating phytoplankton', 'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_zooexcrphy = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'zooexcrdia', 'Excretion rate of zooplankton eating microphytoplankton', 'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_zooexcrdia = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'zooexcrsdet', 'Excretion rate of zooplankton eating small detritus', 'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_zooexcrsdet = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'zooegesphy', 'Egestion rate of zooplankton on phytoplankton', 'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_zooegesphy = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'zooegesdia', 'Egestion rate of zooplankton on microphytoplankton', 'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_zooegesdia = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'zooegessdet', 'Egestion rate of zooplankton on small detritus', 'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_zooegessdet = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'meseps', 'mesozooplankton community-wide prey capture rate coefficient', 'h', 'L', 's', 'm^6/mmolC^2/s', 'f')
    wombat%id_meseps = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'mesprefphy', 'Grazing dietary fraction of mesozooplankton on phytoplankton', 'h', 'L', 's', '[0-1]', 'f')
    wombat%id_mesprefphy = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'mesprefdia', 'Grazing dietary fraction of mesozooplankton on microphytoplankton', 'h', 'L', 's', '[0-1]', 'f')
    wombat%id_mesprefdia = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'mesprefsdet', 'Grazing dietary fraction of mesozooplankton on small detritus', 'h', 'L', 's', '[0-1]', 'f')
    wombat%id_mesprefsdet = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'mesprefldet', 'Grazing dietary fraction of mesozooplankton on large detritus', 'h', 'L', 's', '[0-1]', 'f')
    wombat%id_mesprefldet = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'mesprefzoo', 'Grazing dietary fraction of mesozooplankton on zooplankton', 'h', 'L', 's', '[0-1]', 'f')
    wombat%id_mesprefzoo = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'mesgrazphy', 'Grazing rate of mesozooplankton on phytoplankton', 'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_mesgrazphy = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'mesgrazdia', 'Grazing rate of mesozooplankton on microphytoplankton', 'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_mesgrazdia = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'mesgrazsdet', 'Grazing rate of mesozooplankton on small detritus', 'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_mesgrazsdet = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'mesgrazldet', 'Grazing rate of mesozooplankton on large detritus', 'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_mesgrazldet = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'mesgrazzoo', 'Grazing rate of mesozooplankton on zooplankton', 'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_mesgrazzoo = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'mesmorl', 'Linear mortality of mesozooplankton', 'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_mesmorl = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'mesmorq', 'Quadratic (density-dependent) mortality of mesozooplankton', 'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_mesmorq = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'mesassiphy', 'Assimilation into biomass of mesozooplankton feeding on nanophytoplankton', &
        'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_mesassiphy = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'mesassidia', 'Assimilation into biomass of mesozooplankton feeding on microphytoplankton', &
        'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_mesassidia = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'mesassisdet', 'Assimilation into biomass of mesozooplankton feeding on small detritus', &
        'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_mesassisdet = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'mesassildet', 'Assimilation into biomass of mesozooplankton feeding on large detritus', &
        'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_mesassildet = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'mesassizoo', 'Assimilation into biomass of mesozooplankton feeding on microzooplankton', &
        'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_mesassizoo = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'mesexcrphy', 'Excretion rate of mesozooplankton eating phytoplankton', 'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_mesexcrphy = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'mesexcrdia', 'Excretion rate of mesozooplankton eating microphytoplankton', 'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_mesexcrdia = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'mesexcrsdet', 'Excretion rate of mesozooplankton eating small detritus', 'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_mesexcrsdet = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'mesexcrldet', 'Excretion rate of mesozooplankton eating large detritus', 'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_mesexcrldet = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'mesexcrzoo', 'Excretion rate of mesozooplankton eating zooplankton', 'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_mesexcrzoo = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'mesegesphy', 'Egestion rate of mesozooplankton on phytoplankton', 'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_mesegesphy = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'mesegesdia', 'Egestion rate of mesozooplankton on microphytoplankton', 'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_mesegesdia = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'mesegessdet', 'Egestion rate of mesozooplankton on small detritus', 'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_mesegessdet = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'mesegesldet', 'Egestion rate of mesozooplankton on large detritus', 'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_mesegesldet = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'mesegeszoo', 'Egestion rate of mesozooplankton on zooplankton', 'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_mesegeszoo = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'reminrpoc', 'Rate of hydrolysation of particulate organic matter', 'h', 'L', 's', '/s', 'f')
    wombat%id_reminrpoc = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'reminrdoc', 'Rate of remineralisation of dissolved organic matter', 'h', 'L', 's', '/s', 'f')
    wombat%id_reminrdoc = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'docremi', 'Remineralisation of dissolved organic carbon', 'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_docremi = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'sdetremi', 'Hydrolysation of small detritus', 'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_sdetremi = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'ldetremi', 'Hydrolysation of large detritus', 'h', 'L', 's', 'molC/kg/s', 'f')
    wombat%id_ldetremi = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'sdetferemi', 'Hydrolysation of small detrital iron', 'h', 'L', 's', 'molFe/kg/s', 'f')
    wombat%id_sdetferemi = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'ldetferemi', 'Hydrolysation of large detrital iron', 'h', 'L', 's', 'molFe/kg/s', 'f')
    wombat%id_ldetferemi = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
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
        'zoodiss', 'Dissolution of CaCO3 due to microzooplankton grazing', 'h', 'L', 's', 'molCaCO3/kg/s', 'f')
    wombat%id_zoodiss = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'mesdiss', 'Dissolution of CaCO3 due to mesozooplankton grazing', 'h', 'L', 's', 'molCaCO3/kg/s', 'f')
    wombat%id_mesdiss = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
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
        'aoa_loxy', 'Limitation of Ammonia Oxidizing Archaea by oxygen', 'h', 'L', 's', '[0-1]', 'f')
    wombat%id_aoa_loxy = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'aoa_lnh4', 'Limitation of Ammonia Oxidizing Archaea by ammonium', 'h', 'L', 's', '[0-1]', 'f')
    wombat%id_aoa_lnh4 = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'aoa_mu', 'Realized growth rate of Ammonia Oxidizing Archaea', 'h', 'L', 's', '/s', 'f')
    wombat%id_aoa_mu = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'aox_lnh4', 'Limitation of Anammox bacteria by ammonium', 'h', 'L', 's', '[0-1]', 'f')
    wombat%id_aox_lnh4 = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'aox_mu', 'Realized growth rate of Anammox bacteria', 'h', 'L', 's', '/s', 'f')
    wombat%id_aox_mu = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'nitrfix', 'Nitrogen fixation rate (NH4 production)', 'h', 'L', 's', '[molN/kg/s]', 'f')
    wombat%id_nitrfix = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

        vardesc_temp = vardesc( &
        'ammox', 'Ammonia Oxidation rate (NH4 consumption)', 'h', 'L', 's', '[molN/kg/s]', 'f')
    wombat%id_ammox = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'anammox', 'Anammox rate (NH4 consumption)', 'h', 'L', 's', '[molN/kg/s]', 'f')
    wombat%id_anammox = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'sdet_density', 'Mean density of small detrital particles', 'h', 'L', 's', 'kg/m3', 'f')
    wombat%id_sdet_density = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'ldet_density', 'Mean density of large detrital particles', 'h', 'L', 's', 'kg/m3', 'f')
    wombat%id_ldet_density = register_diag_field(package_name, vardesc_temp%name, axes(1:3), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'zeuphot', 'Depth of the euphotic zone (%1 incident light)', 'h', '1', 's', 'm', 'f')
    wombat%id_zeuphot = register_diag_field(package_name, vardesc_temp%name, axes(1:2), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'sdet_radius', 'Mean radius of small detrital particles', 'h', '1', 's', 'm', 'f')
    wombat%id_sdet_radius = register_diag_field(package_name, vardesc_temp%name, axes(1:2), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'ldet_radius', 'Mean radius of large detrital particles', 'h', '1', 's', 'm', 'f')
    wombat%id_ldet_radius = register_diag_field(package_name, vardesc_temp%name, axes(1:2), &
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
        'sednh4', 'Ammonium concentration in the bottom layer', 'h', '1', 's', 'mol/kg', 'f')
    wombat%id_sednh4 = register_diag_field(package_name, vardesc_temp%name, axes(1:2), &
        init_time, vardesc_temp%longname, vardesc_temp%units, missing_value=missing_value1)

    vardesc_temp = vardesc( &
        'sedsil', 'Silicic acid  in the bottom layer', 'h', '1', 's', 'mol/kg', 'f')
    wombat%id_sedsil = register_diag_field(package_name, vardesc_temp%name, axes(1:2), &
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

  end subroutine generic_WOMBATmid_register_diag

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

    !=======================================================================
    ! NPZD parameters
    !=======================================================================
    ! dts: note the parameter units and default values are as used by WOMBAT
    ! v3 in ACCESS-OM2 and ACCESS-ESM1.5. Unit conversions are done
    ! internally to account for the different units carried in this generic
    ! version of WOMBATmid.

    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~!
    !~~~~~~~~~~~~~~~~~~~~~~~ Phytoplankton ~~~~~~~~~~~~~~~~~~~~~~~!

    ! Initial slope of P-I curve for nano-phytoplankton [mol Chl (mol C)-1 (W m-2)-1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('alphabio_phy', wombat%alphabio_phy, 3.50)

    ! Autotrophy maximum growth rate parameter a for nano-phytoplankton [s-1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('abioa_phy', wombat%abioa_phy, 1.25/86400.0)

    ! Autotrophy maximum growth rate parameter b for nano-phytoplankton [dimensionless]
    ! Q10 = b^(10)
    !-----------------------------------------------------------------------
    call g_tracer_add_param('bbioa_phy', wombat%bbioa_phy, 1.050)

    ! Initial slope of P-I curve for microphytoplankton [mol Chl (mol C)-1 (W m-2)-1]
    ! "When diatoms are compared to other groups of phytoplankton, they tend to differ
    !  in their light-related traits and appear to have high α and high μmax (Edwards et al., 2015)."
    !  [quote from Litchman (2022): Trait-based diatom ecology, in "The Molecular Life of Diatoms"]
    !  [Edwards et al. 2015 Limnol Oceanogr 60:540–552]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('alphabio_dia', wombat%alphabio_dia, 3.0)

    ! Initial slope of P-I curve for trichodesmium [mol Chl (mol C)-1 (W m-2)-1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('alphabio_tri', wombat%alphabio_tri, 1.0)

    ! Autotrophy maximum growth rate parameter a for microphytoplankton [s-1]
    ! [Anderson et al., 2021 Nat Communications]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('abioa_dia', wombat%abioa_dia, 1.40/86400.0)

    ! Autotrophy maximum growth rate parameter b for microphytoplankton [dimensionless]
    ! Q10 = b^(10)
    !-----------------------------------------------------------------------
    call g_tracer_add_param('bbioa_dia', wombat%bbioa_dia, 1.060)

    ! Heterotrophy maximum growth rate parameter b [dimensionless]
    ! Q10 = b^(10)
    !-----------------------------------------------------------------------
    call g_tracer_add_param('bbioh', wombat%bbioh, 1.072)

    ! Nano-phytoplankton half saturation constant for nitrogen uptake [mmolN/m3]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('phykn', wombat%phykn, 1.5)

    ! Nano-phytoplankton half saturation constant for iron uptake [umolFe/m3]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('phykf', wombat%phykf, 0.7)

    ! Nano-phytoplankton half saturation minimum scaler [dimensionless]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('phykminscale', wombat%phykminscale, 0.1)

    ! Nano-phytoplankton allometric exponent for half-saturation coefficient
    !  Wickman et al. (2024) suggests 0.37
    !-----------------------------------------------------------------------
    call g_tracer_add_param('phyallomexp', wombat%phyallomexp, 0.37)

    ! Nano-phytoplankton preference for ammonium over nitrate [dimensionless]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('phyprefnh4', wombat%phyprefnh4, 5.0)

    ! Nano-phytoplankton minimum quota of chlorophyll to carbon [mol Chl (mol C)-1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('phyminqc', wombat%phyminqc, 0.004)

    ! Nano-phytoplankton maximum quota of chlorophyll to carbon [mol Chl (mol C)-1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('phymaxqc', wombat%phymaxqc, 0.025)

    ! Timescale of chlorophyll synthesis by nano-phytoplankton [s]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('phytauqc', wombat%phytauqc, 86400.0)

    ! Nano-phytoplankton optimal quota of iron to carbon [mol Fe (mol C)-1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('phyoptqf', wombat%phyoptqf, 10e-6)

    ! Nano-phytoplankton maximum quota of iron to carbon [mol Fe (mol C)-1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('phymaxqf', wombat%phymaxqf, 50e-6)

    ! Nano-phytoplankton linear mortality rate constant [s-1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('phylmor', wombat%phylmor, 0.0025/86400.0)

    ! Nano-phytoplankton quadratic mortality rate constant [(mmol C m-3)-1 s-1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('phyqmor', wombat%phyqmor, 0.05/86400.0)

    ! microphytoplankton half saturation constant for nitrogen uptake [mmolN/m3]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('diakn', wombat%diakn, 2.7)

    ! microphytoplankton half saturation constant for iron uptake [umolFe/m3]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('diakf', wombat%diakf, 1.0)

    ! microphytoplankton half saturation constant for silicic acid uptake [mmolSi/m3]
    !-----------------------------------------------------------------------
    !  - minimal Ks in natural assemblages of 0.5 - 0.9 mmolSi/m3
    !    [Nelson & Brzezinski, 1990, Marine Ecology Progress Series, 62, 283-292]
    !  - We set 5.0 here as default due to recalculation of variable Ksi below
    call g_tracer_add_param('diaks', wombat%diaks, 6.6)

    ! Micro-phytoplankton half saturation minimum scaler [dimensionless]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('diakminscale', wombat%diakminscale, 0.1)

    ! Micro-phytoplankton allometric exponent for half-saturation coefficient
    !  Wickman et al. (2024) suggests 0.37
    !-----------------------------------------------------------------------
    call g_tracer_add_param('diaallomexp', wombat%diaallomexp, 0.37)

    ! Micro-phytoplankton preference for ammonium over nitrate [dimensionless]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('diaprefnh4', wombat%diaprefnh4, 5.0)

    ! microphytoplankton minimum quota of chlorophyll to carbon [mol Chl (mol C)-1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('diaminqc', wombat%diaminqc, 0.004)

    ! microphytoplankton maximum quota of chlorophyll to carbon [mol Chl (mol C)-1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('diamaxqc', wombat%diamaxqc, 0.045)

    ! Timescale of chlorophyll synthesis by micro-phytoplankton [s]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('diatauqc', wombat%diatauqc, 86400.0)

    ! microphytoplankton optimal quota of iron to carbon [mol Fe (mol C)-1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('diaoptqf', wombat%diaoptqf, 10e-6)

    ! microphytoplankton maximum quota of iron to carbon [mol Fe (mol C)-1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('diamaxqf', wombat%diamaxqf, 50e-6)

    ! microphytoplankton minimal quota of silicon to carbon to build a valve [mol Si (mol C)-1]
    !   Brzezinksi (1985) J. Phycology, 21, 347-357
    !-----------------------------------------------------------------------
    call g_tracer_add_param('diaminqs', wombat%diaminqs, 0.04)

    ! microphytoplankton optimal quota of silicon to carbon [mol Si (mol C)-1]
    !   Brzezinksi (1985) J. Phycology, 21, 347-357
    !-----------------------------------------------------------------------
    call g_tracer_add_param('diaoptqs', wombat%diaoptqs, 0.13)

    ! microphytoplankton maximum quota of silicon to carbon [mol Si (mol C)-1]
    !  Brzezinski et al., (2003) Deep-Sea Research II, 50, 619-633
    !-----------------------------------------------------------------------
    call g_tracer_add_param('diamaxqs', wombat%diamaxqs, 0.42)

    ! microphytoplankton maximum uptake rate of silicon to carbon [mol Si (mol C)-1 s-1]
    !  1.2 - 950 fmol Si cell h-1 [Kolbe & Brunner 2022, in "Molecular Life of Diatoms"]
    !  We take a constrained range of 10-100 fmol Si cell h-1
    !  for a 100 pg C cell (8.3 pmol), this maps to roughly 0.0012 - 0.012 mol Si/mol C h-1
    !  which is roughly 0.03 to 0.3 mol Si/mol C day-1
    !-----------------------------------------------------------------------
    call g_tracer_add_param('diaVmaxs', wombat%diaVmaxs, 0.14/86400.0)

    ! microphytoplankton linear mortality rate constant [s-1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('dialmor', wombat%dialmor, 0.0025/86400.0)

    ! microphytoplankton quadratic mortality rate constant [(mmol C m-3)-1 s-1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('diaqmor', wombat%diaqmor, 0.05/86400.0)

    ! Maximum fraction of NPP that can be routed to DOC exudation by phytoplankton [dimensionless]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('overflow', wombat%overflow, 0.50)

    ! Trichodesmium half saturation constant for iron uptake [µmolFe/m3]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('trikf', wombat%trikf, 0.125)

    ! Trichodesmium typical chlorophyll to carbon ratio [mol Chl (mol C)-1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('trichlc', wombat%trichlc, 0.01)

    ! Trichodesmium typical nitrogen to carbon ratio [mol N (mol C)-1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('trin2c', wombat%trin2c, 50.0/300.0)

    ! Nanophytoplankton biomass threshold to scale recycling [mmolC/m3]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('phybiot', wombat%phybiot, 0.6)

    ! Microphytoplankton biomass threshold to scale recycling [mmolC/m3]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('diabiot', wombat%diabiot, 0.6)

    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~!
    !~~~~~~~~~~~~~~~~~~~~~~~~ Zooplankton ~~~~~~~~~~~~~~~~~~~~~~~~!

    ! Micro-zooplankton carbon bulk ingestion efficiency [mol C (mol C)-1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('zooCingest', wombat%zooCingest, 0.95)

    ! Micro-zooplankton carbon assimilation efficiency [mol C (mol C)-1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('zooCassim', wombat%zooCassim, 0.45)

    ! Micro-zooplankton iron bulk ingestion efficiency [mol Fe (mol Fe)-1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('zooFeingest', wombat%zooFeingest, 0.20)

    ! Micro-zooplankton iron assimilation efficiency [mol Fe (mol Fe)-1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('zooFeassim', wombat%zooFeassim, 0.82)

    ! Micro-zooplankton fraction of excretion to DOC [dimensionless]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('zooexcrdom', wombat%zooexcrdom, 0.35)

    ! Micro-zooplankton reduced grazing efficiency at low oxygen concentrations [mmol O2/m3]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('zooo2efold', wombat%zooo2efold, 10.0)

    ! Micro-zooplankton maximum grazing rate constant [s-1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('zoogmax', wombat%zoogmax, 2.5/86400.0)

    ! Micro-zooplankton prey capture rate constant for nanophytoplankton [(mmol C m-3)-2 s-1]
    !  - e.g., ciliates feeding on small (nano/pico)phytoplankton
    !  - aim for half-saturation coefficent B1/2 = 2.5 mmolC/m3, where B1/2 = (gmax/eps)^(0.5)
    !-----------------------------------------------------------------------
    call g_tracer_add_param('zooepsphy', wombat%zooepsphy, 0.20/86400.0)

    ! Micro-zooplankton prey capture rate constant for microphytoplankton [(mmol C m-3)-2 s-1]
    !  - e.g., larger ciliates feeding on smaller diatoms and other microphytoplankton
    !  - aim for half-saturation coefficent B1/2 = 3.5 mmolC/m3, where B1/2 = (gmax/eps)^(0.5)
    !-----------------------------------------------------------------------
    call g_tracer_add_param('zooepsdia', wombat%zooepsdia, 0.20/86400.0)

    ! Micro-zooplankton prey capture rate constant for small detritus [(mmol C m-3)-2 s-1]
    !  - e.g., protozoa grazing on slowly sinking detrital particles
    !  - aim for half-saturation coefficent B1/2 = 5.0 mmolC/m3, where B1/2 = (gmax/eps)^(0.5)
    !-----------------------------------------------------------------------
    call g_tracer_add_param('zooepssdet', wombat%zooepssdet, 0.20/86400.0)

    ! Micro-zooplankton preference for nano-phytoplankton [dimensionless]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('zprefphy', wombat%zprefphy, 1.0)

    ! Micro-zooplankton preference for microphytoplankton [dimensionless]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('zprefdia', wombat%zprefdia, 0.70)

    ! Micro-zooplankton preference for small detritus [dimensionless]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('zprefsdet', wombat%zprefsdet, 1.0)

    ! Micro-zooplankton respiration rate constant [s-1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('zoolmor', wombat%zoolmor, 0.02/86400.0)

    ! Micro-zooplankton quadratic mortality rate constant [(mmol C m-3)-1 s-1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('zooqmor', wombat%zooqmor, 0.05/86400.0)

    ! Mesozooplankton carbon bulk ingestion efficiency [mol C (mol C)-1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('mesCingest', wombat%mesCingest, 0.85)

    ! Mesozooplankton carbon assimilation efficiency [mol C (mol C)-1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('mesCassim', wombat%mesCassim, 0.575)

    ! Mesozooplankton iron bulk ingestion efficiency [mol Fe (mol Fe)-1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('mesFeingest', wombat%mesFeingest, 0.21)

    ! Mesozooplankton iron assimilation efficiency [mol Fe (mol Fe)-1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('mesFeassim', wombat%mesFeassim, 0.65)

    ! Mesozooplankton fraction of excretion to DOC [dimensionless]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('mesexcrdom', wombat%mesexcrdom, 0.12)

    ! Meso-zooplankton reduced grazing efficiency at low oxygen concentrations [mmol O2/m3]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('meso2efold', wombat%meso2efold, 10.0)

    ! Zooplankton dissolution efficiency of CaCO3 within guts [dimensionless]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('fgutdiss', wombat%fgutdiss, 0.80)

    ! Mesozooplankton maximum grazing rate constant [s-1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('mesgmax', wombat%mesgmax, 0.80/86400.0)

    ! Mesozooplankton prey capture rate constant for nanophytoplankton [(mmol C m-3)-2 s-1]
    !  - e.g., appendicularians filter feeding on small phytoplankton
    !  - aim for half-saturation coefficent B1/2 = 3.0 mmolC/m3, where B1/2 = (gmax/eps)^(0.5)
    !-----------------------------------------------------------------------
    call g_tracer_add_param('mesepsphy', wombat%mesepsphy, 0.175/86400.0)

    ! Mesozooplankton prey capture rate constant for microphytoplankton [(mmol C m-3)-2 s-1]
    !  - e.g., copepods preying on diatoms and other microphytoplankton
    !  - aim for half-saturation coefficent B1/2 = 2.5 mmolC/m3, where B1/2 = (gmax/eps)^(0.5)
    !-----------------------------------------------------------------------
    call g_tracer_add_param('mesepsdia', wombat%mesepsdia, 0.175/86400.0)

    ! Mesozooplankton prey capture rate constant for small detritus [(mmol C m-3)-2 s-1]
    !  - e.g., appendicularians filter feeding on fine detritus
    !  - aim for half-saturation coefficent B1/2 = 3.5 mmolC/m3, where B1/2 = (gmax/eps)^(0.5)
    !-----------------------------------------------------------------------
    call g_tracer_add_param('mesepssdet', wombat%mesepssdet, 0.175/86400.0)

    ! Mesozooplankton prey capture rate constant for large detritus [(mmol C m-3)-2 s-1]
    !  - e.g., copepods consuming sinking aggregates of marine snow
    !  - aim for half-saturation coefficent B1/2 = 10.0 mmolC/m3, where B1/2 = (gmax/eps)^(0.5)
    !-----------------------------------------------------------------------
    call g_tracer_add_param('mesepsldet', wombat%mesepsldet, 0.175/86400.0)

    ! Mesozooplankton prey capture rate constant for microzooplankton [(mmol C m-3)-2 s-1]
    !  - e.g., chaetognaths preying on copepods; copepods consuming ciliates
    !  - aim for half-saturation coefficent B1/2 = 5.0 mmolC/m3, where B1/2 = (gmax/eps)^(0.5)
    !-----------------------------------------------------------------------
    call g_tracer_add_param('mesepszoo', wombat%mesepszoo, 0.175/86400.0)

    ! Mesozooplankton preference for phytoplankton [dimensionless]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('mprefphy', wombat%mprefphy, 0.1)

    ! Mesozooplankton preference for microphytoplankton [dimensionless]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('mprefdia', wombat%mprefdia, 1.0)

    ! Mesozooplankton preference for small detritus [dimensionless]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('mprefsdet', wombat%mprefsdet, 1.0)

    ! Mesozooplankton preference for large detritus (aggregates) [dimensionless]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('mprefldet', wombat%mprefldet, 1.0)

    ! Mesozooplankton preference for micro-zooplankton [dimensionless]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('mprefzoo', wombat%mprefzoo, 1.0)

    ! Mesozooplankton respiration rate constant [s-1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('meslmor', wombat%meslmor, 0.001/86400.0)

    ! Mesozooplankton quadratic mortality rate constant [(mmol C m-3)-1 s-1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('mesqmor', wombat%mesqmor, 0.25/86400.0)

    ! Prey switching exponent for microzooplantkon [van Leeuwen et al. (2013), J. Theor. Biol.]
    ! when <1, more even feeding across prey items
    ! when =1, grazing proportional to prey biomasses
    ! when >1, overweighting abundant prey and downweighting scarce prey
    !-----------------------------------------------------------------------
    call g_tracer_add_param('zoopreyswitch', wombat%zoopreyswitch, 2.0)

    ! Prey switching exponent for mesozooplantkon [van Leeuwen et al. (2013), J. Theor. Biol.]
    ! when <1, more even feeding across prey items
    ! when =1, grazing proportional to prey biomasses
    ! when >1, overweighting abundant prey and downweighting scarce prey
    !-----------------------------------------------------------------------
    call g_tracer_add_param('mespreyswitch', wombat%mespreyswitch, 2.0)

    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~!
    !~~~~~~~~~~~~~~~~~~~~~~~~~~ Detritus ~~~~~~~~~~~~~~~~~~~~~~~~~!

    ! Detritus hydrolyzation rate constant [(mmol C m-3)-1 s-1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('detqrem', wombat%detqrem, 1.0/86400.0)

    ! Dissolved organic matter remineralisation rate constant [(mmol C m-3)-1 s-1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('docqrem', wombat%docqrem, 0.01/86400.0)

    ! Porosity of sinking small detritus [dimensionless]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('sdetphi', wombat%sdetphi, 0.10)

    ! Porosity of sinking large aggregated detritus [dimensionless]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('ldetphi', wombat%ldetphi, 0.95)

    ! Base radius of nanophytoplankton [µm]
    !  2–20 µm in diameter
    !-----------------------------------------------------------------------
    call g_tracer_add_param('phyrad0', wombat%phyrad0, 15.0)

    ! Base radius of microphytoplankton [µm]
    !  20–200 µm in diameter
    !-----------------------------------------------------------------------
    call g_tracer_add_param('diarad0', wombat%diarad0, 100.0)

    ! Base radius of microzooplankton [µm]
    !  takes into account fecal pellets / waste produced
    !-----------------------------------------------------------------------
    call g_tracer_add_param('zoorad0', wombat%zoorad0, 32.0)

    ! Base radius of mesoozooplankton [µm]
    !  takes into account fecal pellets / waste produced
    !  [Hatton et al. 2021 Sci Adv - near 1mm]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('mesrad0', wombat%mesrad0, 650.0)

    ! Density of organic detritus [kg/m3]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('detrho', wombat%detrho, 1250.0)

    ! Density of calcium carbonate [kg/m3]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('caco3rho', wombat%caco3rho, 2710.0)

    ! Density of biogenic opal [kg/m3]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('bsirho', wombat%bsirho, 2000.0)

    ! CaCO3 remineralisation rate constant [1/s]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('caco3lrem', wombat%caco3lrem, 0.01/86400.0)

    ! CaCO3 inorganic fraction (PIC:POC) [mol C (mol C)-1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('f_inorg', wombat%f_inorg, 0.04)

    ! Maximum fraction of PIC to POC during production of CaCO3 [molC/molC]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('pic2pocmax', wombat%pic2pocmax, 0.3)

    ! CaCO3 dissolution factor due to calcite undersaturation (s-1)
    !-----------------------------------------------------------------------
    call g_tracer_add_param('disscal', wombat%disscal, 0.35/86400.0)

    ! CaCO3 dissolution factor due to aragonite undersaturation (s-1)
    !-----------------------------------------------------------------------
    call g_tracer_add_param('dissara', wombat%dissara, 0.02/86400.0)

    ! CaCO3 dissolution factor due to detritus remineralisation creating
    !  anoxic microenvironment (mol C in CaCO3 per mol C remineralised)
    !-----------------------------------------------------------------------
    call g_tracer_add_param('dissdet', wombat%dissdet, 0.41)

    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~!
    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~ Iron ~~~~~~~~~~~~~~~~~~~~~~~~~~~!

    ! Background concentration of weak iron-binding ligand [µmol/m3]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('ligW', wombat%ligW, 2.0)

    ! Background concentration of strong iron-binding ligand [µmol/m3]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('ligS', wombat%ligS, 0.7)

    ! Set floor for dissolved iron concentration based on the measurement detection limit [µmol/m3]
    ! Worsford et al., 2014 Mar. Chem. says anywhere between 10 - 50 pM
    !-----------------------------------------------------------------------
    call g_tracer_add_param('dfefloor', wombat%dfefloor, 0.040)

    ! Minimum fraction of dissolved iron apportioned to colloidal iron [1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('fecolminfrac', wombat%fecolminfrac, 0.1)

    ! Scavenging of Fe` onto biogenic particles [(mmolC/m3)-1 s-1]
    !-----------------------------------------------------------------------
    ! Ye et al., 2011 (Biogeosciences) find scavenging rates of 30 - 750
    ! (kg/m3)-1 day-1 in mesocosm experiments. Assuming that there are
    ! 40,000 mmol C kg-1 (1 kg of pure carbon contains 83 mol and assuming
    ! that half of marine organic particles are pure carbon by mass means
    ! that roughly 40,000 mmol C kg-1), this translates to scavenging rates
    ! of 0.001 to 0.02 (mmol mass particles / m3)-1 day-1.
    ! NOTE that scavenging becomes less important when colloids dominate.
    call g_tracer_add_param('kscav_dfe', wombat%kscav_dfe, 0.03/86400.0)

    ! Coagulation of dFe onto organic particles [(mmolC/m3)-1 s-1]
    !-----------------------------------------------------------------------
    ! Colloigal coagulation rates are the principal way to remove dFe at high
    ! concentrations. Effectively, when `do_colloidal_shunt == .true.`, the
    ! `kcoag_dfe` parameter sets the maximum dFe concentration via:
    !    [dFe remaining in solution] = dFe_sources / kcoag_dfe
    !  1e-5 ---> coagulation at roughly 0.1 per day in productive surface waters
    !            and 1/1000 per day in deep ocean
    !  1e-6 ---> coagulation at roughly 0.01 per day in productive surface waters
    !            and 1/10000 per day in deep ocean
    call g_tracer_add_param('kcoag_dfe', wombat%kcoag_dfe, 3.0e-7/86400.0)

    ! Rate of aggregation of colloidal iron into authigenic Fe particles [s-1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('kagg_col', wombat%kagg_col, 0.1/86400.0)

    ! Half-saturation coefficient modulating aggregation of colloidal iron [µmolFe/m3]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('kagg_kcol', wombat%kagg_kcol, 2.0)

    ! Rate of dissolution of authigenic iron into dissolved Fe [s-1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('ksafe_dfe', wombat%ksafe_dfe, 1e-4/86400)

    ! Rate of dissolution of larger authigenic iron into dissolved Fe [s-1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('klafe_dfe', wombat%klafe_dfe, 1e-4/86400)

    ! Sinking speed of small authigenic iron (oxyhydroxide) [m/s]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('wsafe', wombat%wsafe, 0.5/86400.0)

    ! Sinking speed of large authigenic iron (oxyhydroxide) [m/s]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('wlafe', wombat%wlafe, 6.0/86400.0)

    ! Base concentration of DOC in the ocean [mmolC/m3]
    call g_tracer_add_param('biodocbase', wombat%biodocbase, 40.0)

    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~!
    !~~~~~~~~~~~~~~~~~~~~~~~~~~ Silicate ~~~~~~~~~~~~~~~~~~~~~~~~~!

    ! Intercept of temperature-dependency of biogenic silica dissolution [Kamatani 1982 Marine Biology]
    !  According to Kamatani (1982), this intercept varies between -7.35 to -10.38 depending on
    !  the diatom species and possibly the degree roughness and biological film strength
    !-----------------------------------------------------------------------
    call g_tracer_add_param('bsi_alpha', wombat%bsi_alpha, -8.4)

    ! Factor increase in biogenic silica dissolution caused by bacterial activity [dimensionless]
    !  Bidle & Azam (1999) found 10x increase in dissolution with bacterial activity
    !-----------------------------------------------------------------------
    call g_tracer_add_param('bsi_fbac', wombat%bsi_fbac, 10.0)

    ! Half-saturation coefficient modulating increase in biogenic silica dissolution due to bacterial activity [mmolC/m3]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('bsi_kbac', wombat%bsi_kbac, 0.5)

    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~!
    !~~~~~~~~~~~~~~~~~~~~~~~ Chemoautotrophy ~~~~~~~~~~~~~~~~~~~~~~~!

    ! Ammonia Oxidizing Archaea half saturation constant for NH4 uptake [mmolN/m3]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('aoa_knh4', wombat%aoa_knh4, 0.1)

    ! Ammonia Oxidizing Archaea diffusive uptake limit for oxygen [(mmol C biomass m-3)-1 s-1)]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('aoa_poxy', wombat%aoa_poxy, 275.0/86400.0)

    ! Ammonia Oxidizing Archaea yield for NH4 [mmolN/mmolC]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('aoa_ynh4', wombat%aoa_ynh4, 11.0)

    ! Ammonia Oxidizing Archaea yield for oxygen [mmolO2/mmolC]
    ! NOTE: in the WOMBAT-full documentation, aoa_yoxy is written as the inverse
    !       of what it is here in the code, in units of mol Biomass per mol O2
    ! Because we don't represent nitrite oxidizing bacteria, we include their O2 yield too
    !-----------------------------------------------------------------------
    call g_tracer_add_param('aoa_yoxy', wombat%aoa_yoxy, 15.5 + 12.9)

    ! Anammox bacteria half saturation constant for ammonium uptake [mmolN/m3]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('aox_kn', wombat%aox_kn, 0.5)

    ! Anammox bacteria maximum growth * biomass rate [s-1]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('aox_mumax', wombat%aox_mumax, 0.0025/86400.0)

    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~!
    !~~~~~~~~~~~~~~~~~~~~~~~~~ Sediments ~~~~~~~~~~~~~~~~~~~~~~~~~!

    ! Bottom thickness [m]
    !-----------------------------------------------------------------------
    ! Thickness over which tracer values are integrated to define the bottom layer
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

    ! Maximum fraction of detrital silica that can be present in the active sediment pool [mol/m2]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('detsisedimentmax', wombat%detsisedimentmax, 1.0)

    ! Set floor on the detrital iron sediment reservoir [umol/m2] in shallow (<=200m) columns.
    ! This replaces the previous approach (taken from WOMBAT legace) of setting the bottom cell
    ! dFe concentration to 1 nM, which led to sharp gradients and associated issues.
    call g_tracer_add_param('detfesedfloor', wombat%detfesedfloor, 60.)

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

    ! Global average surface no3 used for virtual flux correction [mol/kg]
    !-----------------------------------------------------------------------
    call g_tracer_add_param('nh4_global', wombat%nh4_global, 0.05e-06)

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
    real                                    :: as_coeff_wombatmid

    !=======================================================================
    ! Parameters
    !=======================================================================
    ! Add here only the parameters that are required at the time of registeration
    ! (to make flux exchanging ocean tracers known for all PE's)

    ! Air-sea gas exchange coefficient presented in OCMIP2 protocol.
    !-----------------------------------------------------------------------
    ! From Wanninkhof 1992 for steady wind speed (in m/s)
    as_coeff_wombatmid = 0.31 / 3.6e5

    call g_tracer_start_param_list(package_name)

    call g_tracer_add_param('ice_restart_file', wombat%ice_restart_file, 'ice_wombatmid.res.nc')
    call g_tracer_add_param('ocean_restart_file', wombat%ocean_restart_file, 'ocean_wombatmid.res.nc')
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
        flux_param = [ 1.0 ], & ! dts: trunoff supplied in mol/kg
        flux_bottom = .true., &
        flux_virtual = .true.)

    ! Ammonium
    !-----------------------------------------------------------------------
    ! dts: There is currently no sea-ice coupling of Ammonium
    call g_tracer_add(tracer_list, package_name, &
        name = 'nh4', &
        longname = 'Ammonium', &
        units = 'mol/kg', &
        prog = .true., &
        flux_runoff = .true., &
        flux_param = [ 1.0 ], & ! dts: trunoff supplied in mol/kg
        flux_bottom = .true., &
        flux_virtual = .true.)

    ! Silicic acid (H4SiO4)
    !-----------------------------------------------------------------------
    call g_tracer_add(tracer_list, package_name, &
        name = 'sil', &
        longname = 'Silicic acid', &
        units = 'mol/kg', &
        prog = .true., &
        flux_runoff = .true., &
        flux_param = [ 1.0 ], & ! dts: trunoff supplied in mol/kg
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

    ! Microphytoplankton (diatoms)
    !-----------------------------------------------------------------------
    ! dts: There is currently no sea-ice coupling of Microphytoplankton (diatoms)
    call g_tracer_add(tracer_list, package_name, &
        name = 'dia', &
        longname = 'Microphytoplankton (diatoms)', &
        units = 'mol/kg', &
        prog = .true.)

    ! Microphytoplankton (diatoms) Chlorophyll
    !-----------------------------------------------------------------------
    ! dts: There is currently no sea-ice coupling of Microphytoplankton (diatoms)
    call g_tracer_add(tracer_list, package_name, &
        name = 'dchl', &
        longname = 'Microphytoplankton (diatoms) chlorophyll', &
        units = 'mol/kg', &
        prog = .true.)

    ! Microphytoplankton (diatoms) Iron content
    !-----------------------------------------------------------------------
    ! dts: There is currently no sea-ice coupling of Microphytoplankton (diatoms)
    call g_tracer_add(tracer_list, package_name, &
        name = 'diafe', &
        longname = 'Microphytoplankton (diatoms) iron content', &
        units = 'mol/kg', &
        prog = .true.)

    ! Microphytoplankton (diatoms) Silicon content
    !-----------------------------------------------------------------------
    ! dts: There is currently no sea-ice coupling of Microphytoplankton (diatoms)
    call g_tracer_add(tracer_list, package_name, &
        name = 'diasi', &
        longname = 'Microphytoplankton (diatoms) silicon content', &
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
        flux_gas_param = [ as_coeff_wombatmid, 9.7561e-06 ], & ! dts: param(2) converts Pa -> atm
        flux_gas_restart_file = 'ocean_wombatmid_airsea_flux.res.nc')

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

    ! Mesozooplankton
    !-----------------------------------------------------------------------
    call g_tracer_add(tracer_list, package_name, &
        name = 'mes', &
        longname = 'Mesozooplankton', &
        units = 'mol/kg', &
        prog = .true.)

    ! Mesozooplankton iron content
    !-----------------------------------------------------------------------
    call g_tracer_add(tracer_list, package_name, &
        name = 'mesfe', &
        longname = 'Mesozooplankton iron content', &
        units = 'mol/kg', &
        prog = .true.)

    ! Small detritus
    !-----------------------------------------------------------------------
    call g_tracer_add(tracer_list, package_name, &
        name = 'sdet', &
        longname = 'Small detritus', &
        units = 'mol/kg', &
        prog = .true., &
        move_vertical = .true., &
        btm_reservoir = .true.)

    ! Small detrital iron content
    !-----------------------------------------------------------------------
    call g_tracer_add(tracer_list, package_name, &
        name = 'sdetfe', &
        longname = 'Small detrital iron content', &
        units = 'mol/kg', &
        prog = .true., &
        move_vertical = .true., &
        btm_reservoir = .true.)

    ! Large detritus
    !-----------------------------------------------------------------------
    call g_tracer_add(tracer_list, package_name, &
        name = 'ldet', &
        longname = 'Large detritus', &
        units = 'mol/kg', &
        prog = .true., &
        move_vertical = .true., &
        btm_reservoir = .true.)

    ! Large detrital iron content
    !-----------------------------------------------------------------------
    call g_tracer_add(tracer_list, package_name, &
        name = 'ldetfe', &
        longname = 'Large detrital iron content', &
        units = 'mol/kg', &
        prog = .true., &
        move_vertical = .true., &
        btm_reservoir = .true.)

    ! Large detrital silicon content
    !-----------------------------------------------------------------------
    call g_tracer_add(tracer_list, package_name, &
        name = 'ldetsi', &
        longname = 'Large detrital silicon content', &
        units = 'mol/kg', &
        prog = .true., &
        move_vertical = .true., &
        btm_reservoir = .true.)

    ! Dissolved organic carbon
    !-----------------------------------------------------------------------
    call g_tracer_add(tracer_list, package_name, &
        name = 'doc', &
        longname = 'Dissolved organic carbon', &
        units = 'mol/kg', &
        flux_runoff = .true., &
        flux_param = [ 1.0 ], & ! dts: trunoff supplied in mol/kg
        flux_bottom = .true., &
        prog = .true.)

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
        flux_gas_param = [ as_coeff_wombatmid, 9.7561e-06 ], & ! dts: param(2) converts Pa -> atm
        flux_gas_restart_file = 'ocean_wombatmid_airsea_flux.res.nc', &
        flux_runoff = .true., &
        flux_param = [ 1.0 ], & ! dts: trunoff supplied in mol/kg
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
        flux_param = [ 1.0 ], & ! dts: trunoff supplied in mol/kg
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
        flux_param  = [ 1.0 ], & ! dts: conversion to mol/m2/s done in data_table
        flux_bottom = .true.)

    ! Small authigenic Fe
    !-----------------------------------------------------------------------
    call g_tracer_add(tracer_list, package_name, &
        name = 'safe', &
        longname = 'Small authigenic iron', &
        units = 'mol/kg', &
        prog = .true., &
        move_vertical = .true., &
        btm_reservoir = .true.)

    ! Large authigenic Fe (from big aggregates)
    !-----------------------------------------------------------------------
    call g_tracer_add(tracer_list, package_name, &
        name = 'lafe', &
        longname = 'Large authigenic iron', &
        units = 'mol/kg', &
        prog = .true., &
        move_vertical = .true., &
        btm_reservoir = .true.)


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

    ! Detrital iron sitting at base of column as sediment
    !-----------------------------------------------------------------------
    ! dts: included here so included in restart
    call g_tracer_add(tracer_list, package_name, &
        name = 'detfe_sediment', &
        longname = 'Detrital iron at base of column as sediment', &
        units = 'mol m-2', &
        prog = .false.)

    ! Detrital silicon sitting at base of column as sediment
    !-----------------------------------------------------------------------
    ! dts: included here so included in restart
    call g_tracer_add(tracer_list, package_name, &
        name = 'detsi_sediment', &
        longname = 'Detrital silicon at base of column as sediment', &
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
  ! <SUBROUTINE NAME="generic_WOMBATmid_update_from_coupler">
  !  <OVERVIEW>
  !     Modify the values obtained from the coupler if necessary.
  !  </OVERVIEW>
  !
  !  <DESCRIPTION>
  !    Some tracer fields could be modified after values are obtained from
  !    the coupler. This subroutine is the place for specific tracer
  !    manipulations. In WOMBATmid we apply virtual flux corrections due
  !    to salt flux restoring/correction here.
  !  </DESCRIPTION>
  !
  !  <TEMPLATE>
  !   call generic_WOMBATmid_update_from_coupler(tracer_list)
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
  subroutine generic_WOMBATmid_update_from_coupler(tracer_list, ilb, jlb, salt_flux_added)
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

    call g_tracer_get_pointer(tracer_list, 'nh4', 'stf', wombat%p_nh4_stf)
    wombat%nh4_vstf(:,:) = (wombat%nh4_global / wombat%sal_global) * salt_flux_added(:,:) ! [mol/m2/s]
    wombat%p_nh4_stf(:,:) = wombat%p_nh4_stf(:,:) + wombat%nh4_vstf(:,:) ! [mol/m2/s]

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

  end subroutine generic_WOMBATmid_update_from_coupler

  !#######################################################################
  !
  ! <SUBROUTINE NAME="generic_WOMBATmid_update_from_bottom">
  !  <OVERVIEW>
  !   Set values of bottom fluxes and reservoirs
  !  </OVERVIEW>
  !
  !  <DESCRIPTION>
  !   Some tracers could have bottom fluxes and reservoirs. This subroutine
  !   is the place for specific tracer manipulations.
  !   In WOMBATmid, remineralization from the sediment tracers (which
  !   requires temperature) is done in update_from_source. Deposition from
  !   sinking is handled here.
  !  </DESCRIPTION>
  !
  !  <TEMPLATE>
  !   call generic_WOMBATmid_update_from_bottom(tracer_list, dt, tau)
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
  subroutine generic_WOMBATmid_update_from_bottom(tracer_list, dt, tau, model_time)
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
    call g_tracer_get_values(tracer_list, 'sdet', 'btm_reservoir', wombat%sdet_btm, isd, jsd)
    call g_tracer_get_values(tracer_list, 'sdetfe', 'btm_reservoir', wombat%sdetfe_btm, isd, jsd)
    call g_tracer_get_values(tracer_list, 'ldet', 'btm_reservoir', wombat%ldet_btm, isd, jsd)
    call g_tracer_get_values(tracer_list, 'ldetfe', 'btm_reservoir', wombat%ldetfe_btm, isd, jsd)
    call g_tracer_get_values(tracer_list, 'ldetsi', 'btm_reservoir', wombat%ldetsi_btm, isd, jsd)
    call g_tracer_get_values(tracer_list, 'caco3', 'btm_reservoir', wombat%caco3_btm, isd, jsd)
    call g_tracer_get_values(tracer_list, 'safe', 'btm_reservoir', wombat%safe_btm, isd, jsd)
    call g_tracer_get_values(tracer_list, 'lafe', 'btm_reservoir', wombat%lafe_btm, isd, jsd)

    ! Calculate burial of deposited detritus (Dunne et al., 2007) and deposited iron (Dale et al., 2015)
    wombat%fbury(:,:) = 0.0
    wombat%ffebury(:,:) = wombat%ffeburymax ! % iron buried when do_burial == .false. to avoid accumulation
    if (do_burial) then
      do i = isc, iec
        do j = jsc, jec
          if (grid_kmt(i,j) > 0) then
            orgflux = (wombat%sdet_btm(i,j) + wombat%ldet_btm(i,j)) / dt * 86400 * 1e3 ! mmol C m-2 day-1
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
    wombat%p_det_sediment(:,:,1) = wombat%p_det_sediment(:,:,1) &
                                 + (wombat%sdet_btm(:,:) + wombat%ldet_btm(:,:)) * (1.0-wombat%fbury(:,:)) ! [mol/m2]
    call g_tracer_set_values(tracer_list, 'sdet', 'btm_reservoir', 0.0)
    call g_tracer_set_values(tracer_list, 'ldet', 'btm_reservoir', 0.0)

    call g_tracer_get_pointer(tracer_list, 'detfe_sediment', 'field', wombat%p_detfe_sediment)
    wombat%p_detfe_sediment(:,:,1) = wombat%p_detfe_sediment(:,:,1) + &
                                     (wombat%sdetfe_btm(:,:) + wombat%ldetfe_btm(:,:)) * (1.0-wombat%ffebury(:,:)) ! [mol/m2]
    call g_tracer_set_values(tracer_list, 'sdetfe', 'btm_reservoir', 0.0)
    call g_tracer_set_values(tracer_list, 'ldetfe', 'btm_reservoir', 0.0)

    call g_tracer_get_pointer(tracer_list, 'detsi_sediment', 'field', wombat%p_detsi_sediment)
    wombat%p_detsi_sediment(:,:,1) = wombat%p_detsi_sediment(:,:,1) + wombat%ldetsi_btm(:,:) * (1.0-wombat%fbury(:,:)) ! [mol/m2]
    call g_tracer_set_values(tracer_list, 'ldetsi', 'btm_reservoir', 0.0)

    call g_tracer_get_pointer(tracer_list, 'caco3_sediment', 'field', wombat%p_caco3_sediment)
    wombat%p_caco3_sediment(:,:,1) =  wombat%p_caco3_sediment(:,:,1) + wombat%caco3_btm(:,:) * (1.0-wombat%fbury(:,:)) ! [mol/m2]
    call g_tracer_set_values(tracer_list, 'caco3', 'btm_reservoir', 0.0)

    ! Bury all authigenic Fe in sediment
    call g_tracer_set_values(tracer_list, 'safe', 'btm_reservoir', 0.0)
    call g_tracer_set_values(tracer_list, 'lafe', 'btm_reservoir', 0.0)
    wombat%safe_burial(:,:) = wombat%safe_btm(:,:) / dt
    wombat%lafe_burial(:,:) = wombat%lafe_btm(:,:) / dt

    if (do_burial) then
      ! Recalculate burial rate given fraction burial (fbury) plus whatever exceeds the cap in total sediment detritus
      wombat%det_sed_burial(:,:) = ((wombat%sdet_btm(:,:) + wombat%ldet_btm(:,:)) * wombat%fbury(:,:) &
                                 + max(0.0, wombat%p_det_sediment(:,:,1) - wombat%detsedimentmax)) / dt
      wombat%detfe_sed_burial(:,:) = ((wombat%sdetfe_btm(:,:) + wombat%ldetfe_btm(:,:)) * wombat%ffebury(:,:) &
                                   + max(0.0, wombat%p_detfe_sediment(:,:,1) - wombat%detfesedimentmax)) / dt
      wombat%detsi_sed_burial(:,:) = (wombat%ldetsi_btm(:,:) * wombat%fbury(:,:) &
                                   + max(0.0, wombat%p_detsi_sediment(:,:,1) - wombat%detsisedimentmax)) / dt
      wombat%caco3_sed_burial(:,:) = (wombat%caco3_btm(:,:) * wombat%fbury(:,:) &
                                   + max(0.0, wombat%p_caco3_sediment(:,:,1) - wombat%caco3sedimentmax)) / dt
      ! Cap (i.e., bury permanently) any organic detritus and CaCO3 greater than a threshold concentration.
      ! This avoids an unrealistic accumulation of material that exchanges with the overlying water column.
      wombat%p_det_sediment(:,:,1) = min(wombat%p_det_sediment(:,:,1), wombat%detsedimentmax)
      wombat%p_detfe_sediment(:,:,1) = min(wombat%p_detfe_sediment(:,:,1), wombat%detfesedimentmax)
      wombat%p_detsi_sediment(:,:,1) = min(wombat%p_detsi_sediment(:,:,1), wombat%detsisedimentmax)
      wombat%p_caco3_sediment(:,:,1) = min(wombat%p_caco3_sediment(:,:,1), wombat%caco3sedimentmax)
    else
      wombat%det_sed_burial(:,:) = 0.0
      wombat%detfe_sed_burial(:,:) = (wombat%sdetfe_btm(:,:) + wombat%ldetfe_btm(:,:)) * wombat%ffebury(:,:) / dt
      wombat%detsi_sed_burial(:,:) = 0.0
      wombat%caco3_sed_burial(:,:) = 0.0
    endif

    ! Send diagnostics
    !-----------------------------------------------------------------------
    if (wombat%id_det_sed_depst > 0) &
      used = g_send_data(wombat%id_det_sed_depst, (wombat%sdet_btm + wombat%ldet_btm) / dt, model_time, &
          rmask=grid_tmask(:,:,1), is_in=isc, js_in=jsc, ie_in=iec, je_in=jec)

    if (wombat%id_detfe_sed_depst > 0) &
      used = g_send_data(wombat%id_detfe_sed_depst, (wombat%sdetfe_btm + wombat%ldetfe_btm) / dt, model_time, &
          rmask=grid_tmask(:,:,1), is_in=isc, js_in=jsc, ie_in=iec, je_in=jec)

    if (wombat%id_detsi_sed_depst > 0) &
      used = g_send_data(wombat%id_detsi_sed_depst, wombat%ldetsi_btm / dt, model_time, &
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

    if (wombat%id_detsi_sed_burial > 0) &
      used = g_send_data(wombat%id_detsi_sed_burial, wombat%detsi_sed_burial, model_time, &
          rmask=grid_tmask(:,:,1), is_in=isc, js_in=jsc, ie_in=iec, je_in=jec)

    if (wombat%id_caco3_sed_burial > 0) &
      used = g_send_data(wombat%id_caco3_sed_burial, wombat%caco3_sed_burial, model_time, &
          rmask=grid_tmask(:,:,1), is_in=isc, js_in=jsc, ie_in=iec, je_in=jec)

    if (wombat%id_safe_burial > 0) &
      used = g_send_data(wombat%id_safe_burial, wombat%safe_burial, model_time, &
          rmask=grid_tmask(:,:,1), is_in=isc, js_in=jsc, ie_in=iec, je_in=jec)

    if (wombat%id_lafe_burial > 0) &
      used = g_send_data(wombat%id_lafe_burial, wombat%lafe_burial, model_time, &
          rmask=grid_tmask(:,:,1), is_in=isc, js_in=jsc, ie_in=iec, je_in=jec)

  end subroutine generic_WOMBATmid_update_from_bottom

  !#######################################################################
  !
  ! <SUBROUTINE NAME="generic_WOMBATmid_update_from_source">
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
  !   call generic_WOMBATmid_update_from_source(tracer_list, Temp, Salt, &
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
  subroutine generic_WOMBATmid_update_from_source(tracer_list, Temp, Salt,  &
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
    ! Instantaneous values for one cell and biological substep.
    real :: now_phy_kni, now_phy_kfe, now_phy_lnh4, now_phy_lno3
    real :: now_phy_lnit, now_phy_lfer, now_dia_kni, now_dia_kfe
    real :: now_dia_ksi, now_dia_lnh4, now_dia_lno3, now_dia_lnit
    real :: now_dia_lfer, now_dia_lsil, now_reminrpoc, now_reminrdoc
    real :: now_phy_lpar, now_dia_lpar, now_phy_mu, now_dia_mu
    real :: now_phygrow, now_diagrow, now_phydoc, now_diadoc
    real :: now_pchl_mu, now_dchl_mu, now_phy_feupreg, now_phy_fedoreg
    real :: now_dia_feupreg, now_dia_fedoreg, now_dia_sidoreg, now_dia_silupt
    real :: now_fecol, now_ligK, now_feIII, now_felig
    real :: now_fescasafe, now_fescalafe, now_safediss, now_lafediss
    real :: now_disssi, now_bsidiss, now_phymorl, now_diamorl
    real :: now_zoomorl, now_mesmorl, now_zooprefphy, now_zooprefdia
    real :: now_zooprefsdet, now_zooeps, now_zoograzphy, now_zoograzdia
    real :: now_zoograzsdet, now_zooegesphy, now_zooegesdia, now_zooegessdet
    real :: now_zooassiphy, now_zooassidia, now_zooassisdet, now_zooexcrphy
    real :: now_zooexcrdia, now_zooexcrsdet, now_mesprefphy, now_mesprefdia
    real :: now_mesprefsdet, now_mesprefldet, now_mesprefzoo, now_meseps
    real :: now_mesgrazphy, now_mesgrazdia, now_mesgrazsdet, now_mesgrazldet
    real :: now_mesgrazzoo, now_mesegesphy, now_mesegesdia, now_mesegessdet
    real :: now_mesegesldet, now_mesegeszoo, now_mesassiphy, now_mesassidia
    real :: now_mesassisdet, now_mesassildet, now_mesassizoo, now_mesexcrphy
    real :: now_mesexcrdia, now_mesexcrsdet, now_mesexcrldet, now_mesexcrzoo
    real :: now_tri_mumax, now_tri_lfer, now_tri_lpar, now_nitrfix
    real :: now_pic2poc, now_dissratcal, now_dissratara, now_dissratpoc
    real :: now_aoa_loxy, now_aoa_lnh4, now_aoa_mu, now_aox_lnh4
    real :: now_aox_mu, now_ammox, now_anammox, now_phymorq
    real :: now_diamorq, now_zoomorq, now_mesmorq, now_sdetremi
    real :: now_sdetferemi, now_ldetremi, now_ldetferemi, now_docremi
    real :: now_zoodiss, now_mesdiss, now_caldiss, now_aradiss
    real :: now_pocdiss, now_fecoag2safe, now_fecoag2lafe, now_phy_dfeupt
    real :: now_dia_dfeupt
    real, dimension(nbands)                 :: sw_pen
    real                                    :: swpar
    real                                    :: zval, sqrt_zval, zval1, zval2
    real                                    :: g_zoo, g_mes, Xzoo, I_Xzoo, Xmes, I_Xmes
    real                                    :: no3_p, nh4_p, oxy_p, fe_p, sil_p, doc_p, caco3_p, safe_p
    real                                    :: phy_p, dia_p, zoo_p, mes_p, sdet_p, ldet_p, ldetsi_p, lafe_p
    real                                    :: phyfe_p, diafe_p, diasi_p, pchl_p, dchl_p, zoofe_p, mesfe_p, sdetfe_p, ldetfe_p
    real                                    :: no3_mmolm3, nh4_mmolm3, oxy_mmolm3, fe_umolm3, sil_mmolm3
    real                                    :: doc_mmolm3, caco3_mmolm3
    real                                    :: phy_mmolm3, dia_mmolm3, zoo_mmolm3, mes_mmolm3, sdet_mmolm3, ldet_mmolm3
    real                                    :: ldetsi_mmolm3, phyfe_mmolm3, diafe_mmolm3
    real                                    :: I_denom, wzphy, wzdia, wzsdet, wzldet, wzzoo, I_wzsum
    real                                    :: fbc
    real                                    :: P_expl, k_loss, k_zoodiss, k_mesdiss
    real                                    :: k_phydfeupt, k_diadfeupt
    real                                    :: k_fecoag2safe, fecoag2safe_offset
    real                                    :: k_fecoag2lafe, fecoag2lafe_offset
    real, parameter                         :: epsi = 1.0e-30
    real, parameter                         :: pi = 3.14159265358979
    real, parameter                         :: Rgas = 8.314462168 ! J/(K mol)
    real, parameter                         :: T_star = 647.096 ! K
    real, parameter                         :: rho_star = 322.0 ! kg/m3
    real, parameter                         :: mu_star = 1e-6 ! Pa s
    real, dimension(4)                      :: mu0_H
    integer, dimension(21)                  :: mu1_i, mu1_j
    real, dimension(21)                     :: mu1_H
    real                                    :: P_MPa, rho0, rho_w, at, bt, mu_w, mu_w_iapws
    real                                    :: T_hat, rho_hat, invT_hat, mu0, mu1, poly
    real                                    :: invT_hat2, invT_hat3, temp2, temp3, temp4, temp5
    integer                                 :: ichl, iter
    real                                    :: rad_phy, rad_dia, rad_zoo, rad_mes, rad_sdet, rad_ldet
    real                                    :: mass_sdet, mass_ldet, mass_caco3, mass_bsi, mass_small, mass_large
    real                                    :: w1, w2, rho_small, rho_large
    real                                    :: par_phy_mldsum, par_z_mldsum
    real                                    :: chl, ndet, carb, zchl, phy_chlc, dia_chlc
    real                                    :: phy_limnh4, phy_limno3, phy_limdin
    real                                    :: dia_limnh4, dia_limno3, dia_limdin
    real                                    :: phy_pisl, dia_pisl
    real                                    :: zooegesphyfe, zooegesdiafe, zooegessdetfe
    real                                    :: zooassiphyfe, zooassidiafe, zooassisdetfe
    real                                    :: zooexcrphyfe, zooexcrdiafe, zooexcrsdetfe
    real                                    :: mesegesphyfe, mesegesdiafe
    real                                    :: mesegessdetfe, mesegesldetfe, mesegeszoofe
    real                                    :: mesassiphyfe, mesassidiafe
    real                                    :: mesassisdetfe, mesassildetfe, mesassizoofe
    real                                    :: mesexcrphyfe, mesexcrdiafe
    real                                    :: mesexcrsdetfe, mesexcrldetfe, mesexcrzoofe
    real, dimension(:,:), allocatable       :: ek_bgr, par_bgr_mid, par_bgr_top
    real, dimension(:), allocatable         :: wsink1, wsink2
    real, dimension(4,61)                   :: zbgr
    real, dimension(3)                      :: dbgr, cbgr
    real                                    :: ztemk, I_ztemk, fe_sfe, partic, fescaven, inv1, inv2, fe3
    real                                    :: ligW_K, FeL1_mid, FeL2_mid
    real                                    :: fesol1, fesol2, fesol3, fesol4, fesol5, hp, fe3sol
    real                                    :: feagg1, feagg2, feagg3, feagg4, feagg5
    real                                    :: biof, shear
    real                                    :: phy_Fe2C, dia_Fe2C, zoo_Fe2C, mes_Fe2C, sdet_Fe2C, ldet_Fe2C
    real                                    :: dia_Si2C
    real                                    :: theta_opt
    real                                    :: phy_minqfe, phy_maxqfe
    real                                    :: dia_minqfe, dia_maxqfe
    real                                    :: o2lim, no3lim
    real                                    :: hco3, ddic, dcaco3
    real                                    :: dzt_bot, dzt_bot_os
    real                                    :: aoa_Vnh4, aoa_Voxy, aoa_mumax
    real                                    :: K_am_silica, gamma0, alphaH2O, deltaV0, spmvcorrect
    real                                    :: disssi_temp, disssi_usat, disssi_bact
    real, dimension(2)                      :: n_pools, c_pools, si_pools, fe_pools
    logical                                 :: used

    character(len=fm_string_len), parameter :: sub_name = 'generic_WOMBATmid_update_from_source'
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

    !==========================================================================
    ! Constants for calculating water viscosity (IAPWS 2008)
    !==========================================================================
    mu0_H(1) = 1.67752; mu0_H(2) = 2.20462; mu0_H(3) = 0.6366564; mu0_H(4) = -0.241605
    mu1_i = [ &
      0, 1, 2, 3,       & ! j=0
      0, 1, 2, 3,    5, & ! j=1
      0, 1, 2, 3, 4,    & ! j=2
      0, 1,             & ! j=3
      0,       3,       & ! j=4
                  4,    & ! j=5
               3,    5 &
            ] ! j=6
    mu1_j = [ &
      0, 0, 0, 0,       & ! i=0
      1, 1, 1, 1, 1,    & ! i=1
      2, 2, 2, 2, 2,    & ! i=2
      3, 3,             & ! i=3
      4,       4,       & ! i=4
                  5,    & ! i=5
               6,    6  &
            ] ! i=6
    mu1_H = [ &
        0.520094,        & ! i=0, j=0
        0.0850895,       & ! i=1, j=0
       -1.08374,        & ! i=2, j=0
       -0.289555,       & ! i=3, j=0
        0.222531,       & ! i=0, j=1
        0.999115,       & ! i=1, j=1
        1.88797,        & ! i=2, j=1
        1.26613,        & ! i=3, j=1
        0.120573,       & ! i=5, j=1
       -0.281378,       & ! i=0, j=2
       -0.906851,       & ! i=1, j=2
       -0.772479,       & ! i=2, j=2
       -0.489837,       & ! i=3, j=2
       -0.257040,       & ! i=4, j=2
        0.161913,       & ! i=0, j=3
        0.257399,       & ! i=1, j=3
       -0.0325372,      & ! i=0, j=4
        0.0698452,      & ! i=3, j=4
        0.00872102,     & ! i=4, j=5
        -0.00435673,    & ! i=3, j=6
        -0.000593264     & ! i=5, j=6
            ]

    !==========================================================================
    ! Attenuation coefficients for blue, green and red light due to chlorophyll
    !==========================================================================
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
    call g_tracer_get_pointer(tracer_list, 'sil', 'field', wombat%p_sil) ! [mol/kg]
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
           max(0.0, wombat%p_sil(:,:,k,tau)), &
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
           max(0.0, wombat%p_sil(:,:,k,tau)), &
           max(0.0, wombat%p_alk(:,:,k,tau)), &
           wombat%htotallo(:,:), wombat%htotalhi(:,:), &
           wombat%htotal(:,:,k), &
           co2_calc=trim(co2_calc), &
           zt=wombat%zw(:,:,k), &
           co2star=wombat%co2_star(:,:,k), co3_ion=wombat%co3(:,:,k), &
           omega_arag=wombat%omega_ara(:,:,k), omega_calc=wombat%omega_cal(:,:,k))

     endif !} if k.eq.1
    enddo !} do k = 1,nk

    !=======================================================================
    ! Calculate the source terms
    !=======================================================================

    wombat%dynvis_sw(:,:,:) = 1e-3
    wombat%radbio(:,:,:) = 0.0
    wombat%radmid(:,:,:) = 0.0
    wombat%radmld(:,:,:) = 0.0
    wombat%npp3d(:,:,:) = 0.0
    wombat%rpp3d(:,:,:) = 0.0
    wombat%zsp3d(:,:,:) = 0.0
    wombat%phy_mumax(:,:,:) = 0.0
    wombat%phy_mu(:,:,:) = 0.0
    wombat%pchl_mu(:,:,:) = 0.0
    wombat%phy_kni(:,:,:) = 0.0
    wombat%phy_kfe(:,:,:) = 0.0
    wombat%phy_lpar(:,:,:) = 0.0
    wombat%phy_lnit(:,:,:) = 0.0
    wombat%phy_lnh4(:,:,:) = 0.0
    wombat%phy_lno3(:,:,:) = 0.0
    wombat%phy_lfer(:,:,:) = 0.0
    wombat%phy_dfeupt(:,:,:) = 0.0
    wombat%dia_mumax(:,:,:) = 0.0
    wombat%dia_mu(:,:,:) = 0.0
    wombat%dchl_mu(:,:,:) = 0.0
    wombat%dia_kni(:,:,:) = 0.0
    wombat%dia_kfe(:,:,:) = 0.0
    wombat%dia_ksi(:,:,:) = 0.0
    wombat%dia_lpar(:,:,:) = 0.0
    wombat%dia_lnit(:,:,:) = 0.0
    wombat%dia_lnh4(:,:,:) = 0.0
    wombat%dia_lno3(:,:,:) = 0.0
    wombat%dia_lfer(:,:,:) = 0.0
    wombat%dia_lsil(:,:,:) = 0.0
    wombat%dia_dfeupt(:,:,:) = 0.0
    wombat%dia_silupt(:,:,:) = 0.0
    wombat%sileqc(:,:,:) = 0.0
    wombat%disssi(:,:,:) = 0.0
    wombat%bsidiss(:,:,:) = 0.0
    wombat%feIII(:,:,:) = 0.0
    wombat%felig(:,:,:) = 0.0
    wombat%ligK(:,:,:) = 0.0
    wombat%fecol(:,:,:) = 0.0
    wombat%fescasafe(:,:,:) = 0.0
    wombat%fescalafe(:,:,:) = 0.0
    wombat%fesources(:,:,:) = 0.0
    wombat%fefloorsrc(:,:,:) = 0.0
    wombat%fesinks(:,:,:) = 0.0
    wombat%fecoag2safe(:,:,:) = 0.0
    wombat%fecoag2lafe(:,:,:) = 0.0
    wombat%safediss(:,:,:) = 0.0
    wombat%lafediss(:,:,:) = 0.0
    wombat%phy_feupreg(:,:,:) = 0.0
    wombat%phy_fedoreg(:,:,:) = 0.0
    wombat%phygrow(:,:,:) = 0.0
    wombat%phydoc(:,:,:) = 0.0
    wombat%phymorl(:,:,:) = 0.0
    wombat%phymorq(:,:,:) = 0.0
    wombat%dia_feupreg(:,:,:) = 0.0
    wombat%dia_fedoreg(:,:,:) = 0.0
    wombat%dia_sidoreg(:,:,:) = 0.0
    wombat%diagrow(:,:,:) = 0.0
    wombat%diadoc(:,:,:) = 0.0
    wombat%diamorl(:,:,:) = 0.0
    wombat%diamorq(:,:,:) = 0.0
    wombat%zooeps(:,:,:) = 0.0
    wombat%zooprefphy(:,:,:) = 0.0
    wombat%zooprefdia(:,:,:) = 0.0
    wombat%zooprefsdet(:,:,:) = 0.0
    wombat%zoograzphy(:,:,:) = 0.0
    wombat%zoograzdia(:,:,:) = 0.0
    wombat%zoograzsdet(:,:,:) = 0.0
    wombat%zoomorl(:,:,:) = 0.0
    wombat%zoomorq(:,:,:) = 0.0
    wombat%zooassiphy(:,:,:) = 0.0
    wombat%zooassidia(:,:,:) = 0.0
    wombat%zooassisdet(:,:,:) = 0.0
    wombat%zooexcrphy(:,:,:) = 0.0
    wombat%zooexcrdia(:,:,:) = 0.0
    wombat%zooexcrsdet(:,:,:) = 0.0
    wombat%zooegesphy(:,:,:) = 0.0
    wombat%zooegesdia(:,:,:) = 0.0
    wombat%zooegessdet(:,:,:) = 0.0
    wombat%meseps(:,:,:) = 0.0
    wombat%mesprefphy(:,:,:) = 0.0
    wombat%mesprefdia(:,:,:) = 0.0
    wombat%mesprefsdet(:,:,:) = 0.0
    wombat%mesprefldet(:,:,:) = 0.0
    wombat%mesprefzoo(:,:,:) = 0.0
    wombat%mesgrazphy(:,:,:) = 0.0
    wombat%mesgrazdia(:,:,:) = 0.0
    wombat%mesgrazsdet(:,:,:) = 0.0
    wombat%mesgrazldet(:,:,:) = 0.0
    wombat%mesgrazzoo(:,:,:) = 0.0
    wombat%mesmorl(:,:,:) = 0.0
    wombat%mesmorq(:,:,:) = 0.0
    wombat%mesassiphy(:,:,:) = 0.0
    wombat%mesassidia(:,:,:) = 0.0
    wombat%mesassisdet(:,:,:) = 0.0
    wombat%mesassildet(:,:,:) = 0.0
    wombat%mesassizoo(:,:,:) = 0.0
    wombat%mesexcrphy(:,:,:) = 0.0
    wombat%mesexcrdia(:,:,:) = 0.0
    wombat%mesexcrsdet(:,:,:) = 0.0
    wombat%mesexcrldet(:,:,:) = 0.0
    wombat%mesexcrzoo(:,:,:) = 0.0
    wombat%mesegesphy(:,:,:) = 0.0
    wombat%mesegesdia(:,:,:) = 0.0
    wombat%mesegessdet(:,:,:) = 0.0
    wombat%mesegesldet(:,:,:) = 0.0
    wombat%mesegeszoo(:,:,:) = 0.0
    wombat%reminrpoc(:,:,:) = 0.0
    wombat%reminrdoc(:,:,:) = 0.0
    wombat%ldetremi(:,:,:) = 0.0
    wombat%sdetremi(:,:,:) = 0.0
    wombat%ldetferemi(:,:,:) = 0.0
    wombat%sdetferemi(:,:,:) = 0.0
    wombat%docremi(:,:,:) = 0.0
    wombat%pic2poc(:,:,:) = 0.0
    wombat%dissratcal(:,:,:) = 0.0
    wombat%dissratara(:,:,:) = 0.0
    wombat%dissratpoc(:,:,:) = 0.0
    wombat%caldiss(:,:,:) = 0.0
    wombat%aradiss(:,:,:) = 0.0
    wombat%pocdiss(:,:,:) = 0.0
    wombat%zoodiss(:,:,:) = 0.0
    wombat%mesdiss(:,:,:) = 0.0
    wombat%aoa_loxy(:,:,:) = 0.0
    wombat%aoa_lnh4(:,:,:) = 0.0
    wombat%aoa_mu(:,:,:) = 0.0
    wombat%aox_lnh4(:,:,:) = 0.0
    wombat%aox_mu(:,:,:) = 0.0
    wombat%ammox(:,:,:) = 0.0
    wombat%anammox(:,:,:) = 0.0
    wombat%zeuphot(:,:) = 0.0
    wombat%sdet_radius(:,:) = 0.0
    wombat%ldet_radius(:,:) = 0.0
    wombat%sdet_density(:,:,:) = 0.0
    wombat%ldet_density(:,:,:) = 0.0
    wombat%fbury(:,:) = 0.0
    wombat%ffebury(:,:) = 0.0
    wombat%seddep(:,:) = 0.0
    wombat%sedmask(:,:) = 0.0
    wombat%sedtemp(:,:) = 0.0
    wombat%sedsalt(:,:) = 0.0
    wombat%sedno3(:,:) = 0.0
    wombat%sednh4(:,:) = 0.0
    wombat%sedsil(:,:) = 0.0
    wombat%sedo2(:,:) = 0.0
    wombat%seddic(:,:) = 0.0
    wombat%sedalk(:,:) = 0.0
    wombat%sedhtotal(:,:) = 0.0
    wombat%sedco3(:,:) = 0.0
    wombat%sedomega_cal(:,:) = 0.0
    wombat%tri_mumax(:,:,:) = 0.0
    wombat%tri_lpar(:,:,:) = 0.0
    wombat%tri_lfer(:,:,:) = 0.0
    wombat%nitrfix(:,:,:) = 0.0

    ! Allocate and initialise some multi-dimensional variables
    allocate(wsink1(nk)); wsink1(:)=0.0
    allocate(wsink2(nk)); wsink2(:)=0.0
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
    call g_tracer_get_pointer(tracer_list, 'no3', 'field', wombat%p_no3) ! [mol/kg]
    call g_tracer_get_pointer(tracer_list, 'nh4', 'field', wombat%p_nh4) ! [mol/kg]
    call g_tracer_get_pointer(tracer_list, 'sil', 'field', wombat%p_sil) ! [mol/kg]
    call g_tracer_get_pointer(tracer_list, 'phy', 'field', wombat%p_phy) ! [mol/kg]
    call g_tracer_get_pointer(tracer_list, 'pchl', 'field', wombat%p_pchl) ! [mol/kg]
    call g_tracer_get_pointer(tracer_list, 'phyfe', 'field', wombat%p_phyfe) ! [mol/kg]
    call g_tracer_get_pointer(tracer_list, 'dia', 'field', wombat%p_dia) ! [mol/kg]
    call g_tracer_get_pointer(tracer_list, 'dchl', 'field', wombat%p_dchl) ! [mol/kg]
    call g_tracer_get_pointer(tracer_list, 'diafe', 'field', wombat%p_diafe) ! [mol/kg]
    call g_tracer_get_pointer(tracer_list, 'diasi', 'field', wombat%p_diasi) ! [mol/kg]
    call g_tracer_get_pointer(tracer_list, 'zoo', 'field', wombat%p_zoo) ! [mol/kg]
    call g_tracer_get_pointer(tracer_list, 'zoofe', 'field', wombat%p_zoofe) ! [mol/kg]
    call g_tracer_get_pointer(tracer_list, 'mes', 'field', wombat%p_mes) ! [mol/kg]
    call g_tracer_get_pointer(tracer_list, 'mesfe', 'field', wombat%p_mesfe) ! [mol/kg]
    call g_tracer_get_pointer(tracer_list, 'sdet', 'field', wombat%p_sdet) ! [mol/kg]
    call g_tracer_get_pointer(tracer_list, 'sdetfe', 'field', wombat%p_sdetfe) ! [mol/kg]
    call g_tracer_get_pointer(tracer_list, 'ldet', 'field', wombat%p_ldet) ! [mol/kg]
    call g_tracer_get_pointer(tracer_list, 'ldetfe', 'field', wombat%p_ldetfe) ! [mol/kg]
    call g_tracer_get_pointer(tracer_list, 'ldetsi', 'field', wombat%p_ldetsi) ! [mol/kg]
    call g_tracer_get_pointer(tracer_list, 'doc', 'field', wombat%p_doc) ! [mol/kg]
    call g_tracer_get_pointer(tracer_list, 'o2', 'field', wombat%p_o2) ! [mol/kg]
    call g_tracer_get_pointer(tracer_list, 'caco3', 'field', wombat%p_caco3) ! [mol/kg]
    call g_tracer_get_pointer(tracer_list, 'fe', 'field', wombat%p_fe) ! [mol/kg]
    call g_tracer_get_pointer(tracer_list, 'safe', 'field', wombat%p_safe) ! [mol/kg]
    call g_tracer_get_pointer(tracer_list, 'lafe', 'field', wombat%p_lafe) ! [mol/kg]
    call g_tracer_get_pointer(tracer_list, 'dic', 'field', wombat%p_dic) ! [mol/kg]
    call g_tracer_get_pointer(tracer_list, 'alk', 'field', wombat%p_alk) ! [mol/kg]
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
    !    3.  Temperature-dependent heterotrophy and POM-->DOM               !
    !    4.  Light limitation of phytoplankton                              !
    !    5.  Realized growth rate of phytoplankton                          !
    !    6.  Dissolved organic carbon release by phytoplankton              !
    !    7.  Synthesis of chlorophyll                                       !
    !    8.  Phytoplankton uptake of iron                                   !
    !    9.  Phytoplankton uptake of silicic acid                           !
    !    10. Iron chemistry (scavenging, coagulation, dissolution)          !
    !    11. Biogenic silica dissolution                                    !
    !    12. Mortality terms                                                !
    !    13. Zooplankton grazing, egestion, excretion, assimilation         !
    !    14. Implicit nitrogen fixation                                     !
    !    15. Calcium carbonate production and dissolution                   !
    !    16. Chemoautotrophy                                                !
    !    17. Tracer tendencies                                              !
    !    18. Check for conservation of mass                                 !
    !    19. Additional operations on tracers                               !
    !    20. Sinking rates of particulates                                  !
    !    21. Sedimentary processes                                          !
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
        chl = max(0.0, (wombat%p_pchl(i,j,k,tau) + wombat%p_dchl(i,j,k,tau))) * 12.0 / mmol_m3_to_mol_kg
        ! detritus concentration conversion from mol/kg --> mgN/m3 for look-up table
        ndet = max(0.0, (wombat%p_sdet(i,j,k,tau) + wombat%p_ldet(i,j,k,tau))) * 16.0/122.0 * 14.0 / mmol_m3_to_mol_kg
        ! CaCO3 concentration conversion from mol/kg --> kg/m3 for look-up table
        carb = max(0.0,wombat%p_caco3(i,j,k,tau)) / mmol_m3_to_mol_kg * 100.09 * 1e-3 * 1e-3 ! convert to kg/m3

        ! Attenuation coefficients given chlorophyll concentration
        zchl = max(0.01, min(10.0, chl) )
        ichl = nint( 41 + 20.0*log10(zchl) + epsi )
        ek_bgr(k,1) = (zbgr(2,ichl) + ndet * dbgr(1) + carb * cbgr(1)) * dzt(i,j,k) ! [/m * m]
        ek_bgr(k,2) = (zbgr(3,ichl) + ndet * dbgr(2) + carb * cbgr(2)) * dzt(i,j,k) ! [/m * m]
        ek_bgr(k,3) = (zbgr(4,ichl) + ndet * dbgr(3) + carb * cbgr(3)) * dzt(i,j,k) ! [/m * m]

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
        wombat%phy_mumax(i,j,k) = wombat%abioa_phy * wombat%bbioa_phy ** (Temp(i,j,k)) ! [1/s]
        wombat%dia_mumax(i,j,k) = wombat%abioa_dia * wombat%bbioa_dia ** (Temp(i,j,k)) ! [1/s]

      enddo  !} k

    enddo; enddo

    !! pjb - these are no longer used but it is a useful place to save this information
    !wombat%no3_prev(:,:,:) = wombat%p_no3(:,:,:,tau)
    !wombat%nh4_prev(:,:,:) = wombat%p_nh4(:,:,:,tau)
    !wombat%caco3_prev(:,:,:) = wombat%p_caco3(:,:,:,tau)

    do tn = 1,ts_npzd  !{

      do k = 1,nk; do j = jsc,jec; do i = isc,iec;

      ! Optional pathways and cold cells must not inherit a previous cell value.
      now_tri_mumax = 0.0
      now_tri_lpar = 0.0
      now_tri_lfer = 0.0
      now_nitrfix = 0.0
      now_aox_lnh4 = 0.0
      now_aox_mu = 0.0

      ! Save unfloored inventories before each biological substep.
      n_pools(1) = wombat%p_no3(i,j,k,tau) + wombat%p_nh4(i,j,k,tau) + ( &
                   wombat%p_phy(i,j,k,tau) + wombat%p_sdet(i,j,k,tau) + wombat%p_ldet(i,j,k,tau) &
                 + wombat%p_zoo(i,j,k,tau) + wombat%p_mes(i,j,k,tau) + wombat%p_dia(i,j,k,tau) ) * 16/122.0
      c_pools(1) = wombat%p_dic(i,j,k,tau) + wombat%p_phy(i,j,k,tau) + wombat%p_sdet(i,j,k,tau) + &
                 + wombat%p_ldet(i,j,k,tau) + wombat%p_zoo(i,j,k,tau) + wombat%p_mes(i,j,k,tau) + &
                 + wombat%p_caco3(i,j,k,tau) + wombat%p_dia(i,j,k,tau) + wombat%p_doc(i,j,k,tau)
      si_pools(1) = wombat%p_sil(i,j,k,tau) + wombat%p_diasi(i,j,k,tau) + wombat%p_ldetsi(i,j,k,tau)
      fe_pools(1) = wombat%p_fe(i,j,k,tau) + wombat%p_safe(i,j,k,tau) + wombat%p_lafe(i,j,k,tau) &
                  + wombat%p_phyfe(i,j,k,tau) + wombat%p_diafe(i,j,k,tau) + wombat%p_zoofe(i,j,k,tau) &
                  + wombat%p_mesfe(i,j,k,tau) + wombat%p_sdetfe(i,j,k,tau) + wombat%p_ldetfe(i,j,k,tau)

      ! Initialise some floored values and ratios (put into nicer units than mol/kg)
      ! Loss/source coefficients are calculated using the floored values but are applied to the
      ! un-floored tracer values
      phy_p      = max(0.0, wombat%p_phy(i,j,k,tau) )
      dia_p      = max(0.0, wombat%p_dia(i,j,k,tau) )
      pchl_p     = max(0.0, wombat%p_pchl(i,j,k,tau) )
      dchl_p     = max(0.0, wombat%p_dchl(i,j,k,tau) )
      phyfe_p    = max(0.0, wombat%p_phyfe(i,j,k,tau))
      diafe_p    = max(0.0, wombat%p_diafe(i,j,k,tau))
      diasi_p    = max(0.0, wombat%p_diasi(i,j,k,tau))
      zoo_p      = max(0.0, wombat%p_zoo(i,j,k,tau) )
      zoofe_p    = max(0.0, wombat%p_zoofe(i,j,k,tau) )
      mes_p      = max(0.0, wombat%p_mes(i,j,k,tau) )
      mesfe_p    = max(0.0, wombat%p_mesfe(i,j,k,tau) )
      sdet_p     = max(0.0, wombat%p_sdet(i,j,k,tau) )
      sdetfe_p   = max(0.0, wombat%p_sdetfe(i,j,k,tau) )
      ldet_p     = max(0.0, wombat%p_ldet(i,j,k,tau) )
      ldetfe_p   = max(0.0, wombat%p_ldetfe(i,j,k,tau) )
      ldetsi_p   = max(0.0, wombat%p_ldetsi(i,j,k,tau) )
      doc_p      = max(0.0, wombat%p_doc(i,j,k,tau) )
      no3_p      = max(0.0, wombat%p_no3(i,j,k,tau) )
      nh4_p      = max(0.0, wombat%p_nh4(i,j,k,tau) )
      oxy_p      = max(0.0, wombat%p_o2(i,j,k,tau) )
      fe_p       = max(0.0, wombat%p_fe(i,j,k,tau)  )
      sil_p      = max(0.0, wombat%p_sil(i,j,k,tau) )
      caco3_p    = max(0.0, wombat%p_caco3(i,j,k,tau))
      safe_p     = max(0.0, wombat%p_safe(i,j,k,tau) )
      lafe_p     = max(0.0, wombat%p_lafe(i,j,k,tau) )

      phy_mmolm3 = phy_p / mmol_m3_to_mol_kg  ![mmol/m3]
      dia_mmolm3 = dia_p / mmol_m3_to_mol_kg  ![mmol/m3]
      phyfe_mmolm3 = phyfe_p / mmol_m3_to_mol_kg  ![mmol/m3]
      diafe_mmolm3 = diafe_p / mmol_m3_to_mol_kg  ![mmol/m3]
      zoo_mmolm3 = zoo_p / mmol_m3_to_mol_kg  ![mmol/m3]
      mes_mmolm3 = mes_p / mmol_m3_to_mol_kg  ![mmol/m3]
      sdet_mmolm3 = sdet_p / mmol_m3_to_mol_kg  ![mmol/m3]
      ldet_mmolm3 = ldet_p / mmol_m3_to_mol_kg  ![mmol/m3]
      ldetsi_mmolm3 = ldetsi_p / mmol_m3_to_mol_kg  ![mmol/m3]
      doc_mmolm3 = doc_p / mmol_m3_to_mol_kg  ![mmol/m3]
      no3_mmolm3 = no3_p / mmol_m3_to_mol_kg  ![mmol/m3]
      nh4_mmolm3 = nh4_p / mmol_m3_to_mol_kg  ![mmol/m3]
      oxy_mmolm3 = oxy_p / mmol_m3_to_mol_kg  ![mmol/m3]
      fe_umolm3 = fe_p / umol_m3_to_mol_kg  ![umol/m3]
      sil_mmolm3 = sil_p / mmol_m3_to_mol_kg  ![mmol/m3]
      caco3_mmolm3 = caco3_p / mmol_m3_to_mol_kg  ![mmol/m3]

      ! Initialise ratios
      phy_chlc = 0.0
      dia_chlc = 0.0
      phy_Fe2C = 0.0
      dia_Fe2C = 0.0
      zoo_Fe2C = 0.0
      mes_Fe2C = 0.0
      sdet_Fe2C = 0.0
      ldet_Fe2C = 0.0
      dia_Si2C = 0.0

      ! Only calculate these ratios when the denominator is > 0.0
      if (phy_p > 0.0) then
        phy_chlc = pchl_p / phy_p
        phy_Fe2C = phyfe_p / phy_p
      endif
      if (dia_p > 0.0) then
        dia_chlc = dchl_p / dia_p
        dia_Fe2C = diafe_p / dia_p
        dia_Si2C = diasi_p / dia_p
      endif
      if (zoo_p > 0.0) then
        zoo_Fe2C = zoofe_p / zoo_p
      end if
      if (mes_p > 0.0) then
        mes_Fe2C = mesfe_p / mes_p
      end if
      if (sdet_p > 0.0) then
        sdet_Fe2C = sdetfe_p / sdet_p
      end if
      if (ldet_p > 0.0) then
        ldet_Fe2C = ldetfe_p / ldet_p
      end if


      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !  [Step 2] Nutrient limitation of phytoplankton                        !
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!

      ! 1. Allometric scaling of 0.37 (Wickman et al., 2024; Science)
      ! 2. Nitrogen limitation, with NH4 preferred for supporting growth
      ! 3. Iron limiation, with distinct costs associated with chlorophyll, respiration and nitrate reduction

      !!!~~~ Phytoplankton ~~~!!!
      now_phy_kni = wombat%phykn * max(wombat%phykminscale, max(0.0, (phy_mmolm3-wombat%phybiot))**wombat%phyallomexp)
      now_phy_kfe = wombat%phykf * max(wombat%phykminscale, max(0.0, (phy_mmolm3-wombat%phybiot))**wombat%phyallomexp)
      ! Nitrogen limitation (split into NH4 and NO3 uptake limitation terms, with NH4 uptake being 5x more preferred)
      !   See Buchanan et al., (2025) Biogeosciences
      phy_limnh4 = nh4_mmolm3 / (nh4_mmolm3 + now_phy_kni + epsi)
      phy_limno3 = no3_mmolm3 / (no3_mmolm3 + now_phy_kni + epsi)
      phy_limdin = (no3_mmolm3 + nh4_mmolm3) / (no3_mmolm3 + nh4_mmolm3 + now_phy_kni + epsi)
      now_phy_lnh4 = wombat%phyprefnh4 * phy_limdin * phy_limnh4 / (phy_limno3 + wombat%phyprefnh4 * phy_limnh4 + epsi)
      now_phy_lno3 = phy_limdin * phy_limno3 / (phy_limno3 + wombat%phyprefnh4 * phy_limnh4 + epsi)
      now_phy_lnit = now_phy_lno3 + now_phy_lnh4
      ! Iron limitation (Quota model, constants from Flynn & Hipkin 1999)
      phy_minqfe = 0.00167 / 55.85 * max(wombat%phyminqc, phy_chlc)*12 + &
                   1.21e-5 * 14.0 / 55.85 / 7.625 * 0.5 * 1.5 * now_phy_lnit + &
                   1.15e-4 * 14.0 / 55.85 / 7.625 * 0.5 * now_phy_lno3
      now_phy_lfer = min(1.0, max(0.0, (phy_Fe2C - phy_minqfe) / wombat%phyoptqf ))

      !!!~~~ Microphytoplankton ~~~!!!
      now_dia_kni = wombat%diakn * max(wombat%diakminscale, max(0.0, (dia_mmolm3-wombat%diabiot))**wombat%diaallomexp)
      now_dia_kfe = wombat%diakf * max(wombat%diakminscale, max(0.0, (dia_mmolm3-wombat%diabiot))**wombat%diaallomexp)
      now_dia_ksi = wombat%diaks * max(wombat%diakminscale, max(0.0, (dia_mmolm3-wombat%diabiot))**wombat%diaallomexp)
      ! Nitrogen limitation (split into NH4 and NO3 uptake limitation terms, with NH4 uptake being 5x more preferred)
      !   See Buchanan et al., (2025) Biogeosciences
      dia_limnh4 = nh4_mmolm3 / (nh4_mmolm3 + now_dia_kni + epsi)
      dia_limno3 = no3_mmolm3 / (no3_mmolm3 + now_dia_kni + epsi)
      dia_limdin = (no3_mmolm3 + nh4_mmolm3) / (no3_mmolm3 + nh4_mmolm3 + now_dia_kni + epsi)
      now_dia_lnh4 = wombat%diaprefnh4 * dia_limdin * dia_limnh4 / (dia_limno3 + wombat%diaprefnh4 * dia_limnh4 + epsi)
      now_dia_lno3 = dia_limdin * dia_limno3 / (dia_limno3 + wombat%diaprefnh4 * dia_limnh4 + epsi)
      now_dia_lnit = now_dia_lno3 + now_dia_lnh4
      ! Iron limitation (Quota model, constants from Flynn & Hipkin 1999)
      dia_minqfe = 0.00167 / 55.85 * max(wombat%diaminqc, dia_chlc)*12 + &
                   1.21e-5 * 14.0 / 55.85 / 7.625 * 0.5 * 1.5 * now_dia_lnit + &
                   1.15e-4 * 14.0 / 55.85 / 7.625 * 0.5 * now_dia_lno3
      now_dia_lfer = min(1.0, max(0.0, (dia_Fe2C - dia_minqfe) / wombat%diaoptqf ))
      ! Silicic acid limitation (gating constraint on division)
      now_dia_lsil = min(1.0, max(0.0, (dia_Si2C - wombat%diaminqs) / (wombat%diaoptqs - wombat%diaminqs) ))


      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !  [Step 3] Temperature-dependent heterotrophy                          !
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!

      ! Temperature dependance of heterotrophy (applies to zoo and detritus)
      fbc = wombat%bbioh ** (Temp(i,j,k))

      ! Variable rates of remineralisation for POC and DOC
      o2lim = max(0.0, min(1.0, 1.0 - exp(-oxy_mmolm3)))
      now_reminrpoc = wombat%detqrem * fbc
      now_reminrdoc = wombat%docqrem * fbc * o2lim


      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !  [Step 4] Light limitation of phytoplankton                           !
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!

      ! 1. initial slope of Photosynthesis-Irradiance curve
      ! 2. Light limitation

      !!!~~~ Phytoplankton ~~~!!!
      phy_pisl  = max(phy_chlc, wombat%phyminqc) * wombat%alphabio_phy
      now_phy_lpar = (1. - exp(-phy_pisl * wombat%radbio(i,j,k)))

      !!!~~~ Microphytoplankton ~~~!!!
      dia_pisl  = max(dia_chlc, wombat%diaminqc) * wombat%alphabio_dia
      now_dia_lpar = (1. - exp(-dia_pisl * wombat%radbio(i,j,k)))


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
      now_dia_mu = wombat%dia_mumax(i,j,k) * now_dia_lpar * &
                             min(now_dia_lnit, now_dia_lfer) * &
                             now_dia_lsil

      if (nh4_p + no3_p > epsi) then
        now_phygrow = now_phy_mu * phy_p ! [molC/kg/s]
        now_diagrow = now_dia_mu * dia_p ! [molC/kg/s]
      else
        now_phygrow = 0.0
        now_diagrow = 0.0
      endif


      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !  [Step 6] Dissolved organic carbon release by phytoplankton           !
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!

      ! Excess DOC exudation (active exudation via overflow hypothesis; Fogg 1966, 1983; Williams 1990; Carlson & Hansell 2014)
        ! Up to 50% (set by `overflow`) of assimilated carbon can be exuded by phytoplankton as DOC in high light, low nutrient
        ! conditions (Thornton 2014)
        ! Some small amount of DOC is exuded via passive diffusion even in the healthiest phytoplankton (Bjornsen 1988)
        ! If too much DOC is exuded, bacterial competition for nutrients can limit phytoplankton growth (Bratbak & Thingstad, 1985;
        ! Ratnarajah et al. 2021)
        ! However, active release of DOM by mixotrophic phytoplankton can "farm" heterotrophic bacteria (Mitra et al. 2013) (NOT
        ! YET IMPLEMENTED)
      if (phy_p > epsi) then
        zval = wombat%phy_mumax(i,j,k) * now_phy_lpar * phy_p ! Gross carbon fixation
        now_phydoc = min( wombat%overflow * zval, &
                                    max( 0.02 * zval, zval - now_phygrow) )
      else
        now_phydoc = 0.0
      endif
      if (dia_p > epsi) then
        zval = wombat%dia_mumax(i,j,k) * now_dia_lpar * dia_p ! Gross carbon fixation
        now_diadoc = min( wombat%overflow * zval, &
                                    max( 0.02 * zval, zval - now_diagrow) )
      else
        now_diadoc = 0.0
      endif


      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !  [Step 7] Synthesis of chlorophyll                                    !
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!

      ! 1. Estimate the target Chl:C ratio required to support maximum growth
      !    This is a direct approximation of Geider, MacIntyre & Kana (1997):
      !     - Chl increased in response to low light (we use the mean of the MLD)
      !     - Chl decreased in response to N and Fe limitation
      ! 2. Ensure that a minimum chl:c ratio must be maintained by the cell
      ! 3. Estimate the rate that chlorophyll is synthesized towards this optimal
      !    Rates of chlorophyll synthesis are not instantaneous, and take hours to days
      !    Here, we make chlorophyll synthesis respond on a timescale of phytauqc/diatauqc

      !!!~~~ Nanophytoplankton ~~~!!!
      theta_opt = wombat%phymaxqc / (1.0 + &
                  ( wombat%alphabio_phy * wombat%radmld(i,j,k) * wombat%phymaxqc ) &
                 /( epsi + 2.0 * wombat%phy_mumax(i,j,k) * 86400.0 &
                    * max(0.01, min(now_phy_lnit, now_phy_lfer)) ) )
      theta_opt = max(wombat%phyminqc, theta_opt)
      now_pchl_mu = now_phy_mu * pchl_p &
                            + (theta_opt - phy_chlc) / wombat%phytauqc * phy_p

      !!!~~~ Microphytoplankton ~~~!!!
      theta_opt = wombat%diamaxqc / (1.0 + &
                  ( wombat%alphabio_dia * wombat%radmld(i,j,k) * wombat%diamaxqc ) &
                 /( epsi + 2.0 * wombat%dia_mumax(i,j,k) * 86400.0 &
                    * max(0.01, min(now_dia_lnit, now_dia_lfer)) ) )
      theta_opt = max(wombat%diaminqc, theta_opt)
      now_dchl_mu = now_dia_mu * dchl_p &
                            + (theta_opt - dia_chlc) / wombat%diatauqc * dia_p


      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !  [Step 8] Phytoplankton uptake of iron                                !
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!

      ! 1. Maximum iron content of phytoplankton cell
      ! 2. Ensure that dFe uptake increases or decreases in response to cell quota
      ! 3. Iron uptake of phytoplankton (reduced 10-fold in darkness)

      !!!~~~ Nano-phytoplankton ~~~!!!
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
      k_phydfeupt = wombat%phy_mumax(i,j,k) * phy_maxqfe * &
                    max(0.01, now_phy_lpar)**0.5 * &
                    now_phy_feupreg * now_phy_fedoreg * mmol_m3_to_mol_kg &
                    / ((fe_umolm3 + now_phy_kfe) * umol_m3_to_mol_kg)

      !!!~~~ Microphytoplankton ~~~!!!
      dia_maxqfe = dia_mmolm3 * wombat%diamaxqf  !mmol Fe / m3
      if (dia_p > epsi) then
        now_dia_feupreg = (4.0 - 4.5 * now_dia_lfer / &
                                    (now_dia_lfer + 0.5) )
        now_dia_fedoreg = max(0.0, (1.0 - diafe_mmolm3/dia_maxqfe) / &
                                    abs(1.05 - diafe_mmolm3/dia_maxqfe) )
      else
        now_dia_feupreg = 1.0
        now_dia_fedoreg = 1.0
      endif
      ! wombat%dia_dfeupt is handled semi-implicitly. Calculate the semi-implicit rate
      ! constant to be applied in the application of the tracer tendencies (dissolved Fe
      ! equation). Note, only the numerator of the Monod term is treated implicitly
      k_diadfeupt = max(0.0, wombat%dia_mumax(i,j,k) * dia_maxqfe * &
                    max(0.01, now_dia_lpar)**0.5 * &
                    now_dia_feupreg * now_dia_fedoreg * mmol_m3_to_mol_kg &
                    / ((fe_umolm3 + now_dia_kfe) * umol_m3_to_mol_kg))


      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !  [Step 9] Phytoplankton uptake of silicic acid                        !
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!

      ! 1. Ensure that silicic acid uptake can decrease in response to high cell quotas
      ! 2. We purposefully do not up-regulate silicic acid uptake because the mechanism
      !    of highly silicified diatoms is associated with slow growth (and vice versa)
      !    and therefore less dilution of the cell quota, not increased silicic acid uptake
      !    - light limitation of growth increases Si:C by 3-fold [Liu et al., 2016 Frontiers in Marine Science]
      !    - iron limitation of growth increases Si:C by 3-fold [Hutchins & Bruland 1998; Takeda 1998]
      !    These studies report such effects because growth rates slow, but Si uptake does not change
      !    Also, note we use a T-independent maximum uptake rate for silicic acid "diaVmaxs",
      !    which ensures that slower growing diatoms in the cold polar regions take up more Si
      !    per C than faster growing diatoms in the warm tropics [Baines et al., 2010 GBC]

      !!!~~~ Microphytoplankton ~~~!!!
      !  NOTE: "zval" below is different from "dia_lsil" above due to use of "diamaxqs" instead of "diaoptqs"
      zval = min(1.0, max(0.0, (dia_Si2C - wombat%diaminqs) / (wombat%diamaxqs - wombat%diaminqs) ))
      now_dia_sidoreg = max(0.0, (1.0 - zval)**0.5)
      now_dia_silupt = max(0.0, (wombat%diaVmaxs * dia_mmolm3 &
                                     * sil_mmolm3 / (sil_mmolm3 + now_dia_ksi) &
                                     * now_dia_sidoreg )) * mmol_m3_to_mol_kg ! [molSi/kg/s]


      !------------------------------------------------------------------------!
      !------------------------------------------------------------------------!
      !------------------------------------------------------------------------!
      !  [Step 10] Iron chemistry (scavenging, coagulation, dissolution)       !
      !------------------------------------------------------------------------!
      !------------------------------------------------------------------------!
      !------------------------------------------------------------------------!

      ! Estimate solubility of Fe3+ (free Fe) in solution using temperature,
      ! pH and salinity using the equations of Liu & Millero (2002)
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
      now_ligK = 1e-9 * ( 10.0**( (17.27 - 1565.7 * I_ztemk ) &
                                          - 0.7 * wombat%radbio(i,j,k) / (wombat%radbio(i,j,k) + 10.0) ) &
                               + 10.0**( (-2e-4*(wombat%biodocbase + doc_mmolm3) + 0.034) &
                                        *(wombat%biodocbase + doc_mmolm3)  - 1.67*(-log10(hp)) + 24.36 ) )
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
      partic = (sdet_mmolm3*2 + ldet_mmolm3*2 + ldetsi_mmolm3*2 + caco3_mmolm3*8.3) ! total particle concentration [mmol/m3]
      fescaven = now_feIII * (1e-7/86400.0 + wombat%kscav_dfe * partic)
      now_fescasafe = fescaven * (sdet_mmolm3*2 + caco3_mmolm3*8.3) / (partic+epsi)
      now_fescalafe = fescaven * (ldet_mmolm3*2 + ldetsi_mmolm3*2) / (partic+epsi)

      ! Coagulation of colloidal Fe (umol/m3) to form sinking particles (mmol/m3)
      ! Following Tagliabue et al. (2023), make coagulation rate dependent on DOC and Phytoplankton biomass
      ! wombat%fecoag2safe and wombat%fecoag2lafe are handled semi-implicitly. Calculate the
      ! semi-implicit rate constants to be applied in the application of the tracer tendencies
      ! (dissolved Fe equation).
      biof = max(1./3., (phy_mmolm3 + dia_mmolm3) / (phy_mmolm3 + dia_mmolm3 + 0.03))
      shear = merge(1.0, 0.01, wombat%zw(i,j,k) <= hblt_depth(i,j))
      ! Colloidal shunt associated with small particles and DOC (Tagliabue et al., 2023)
      ! NOTE: we recycle "fesol3" because they are already defined as real variables
      feagg1 = 10.8 * biof ! 12 * 3 * 0.3 (Tagliabue et al., 2023; *3 (DOC effect) *0.3 (phytoplankton effect))
      feagg2 = 9.05
      feagg3 = 2.49
      feagg4 = 115.02 * biof ! 127.8 * 3 * 0.3 (Tagliabue et al., 2023; *3 (DOC effect) *0.3 (phytoplankton effect))
      feagg5 = 725.7
      zval1 = ( shear*(feagg1*(wombat%biodocbase + doc_mmolm3) + feagg2*sdet_mmolm3) + feagg3*sdet_mmolm3 &
               + feagg4*(wombat%biodocbase + doc_mmolm3) + feagg5*sdet_mmolm3 ) * wombat%kcoag_dfe
      ! Include an aggregation of colloidal authigenic Fe when concentration of colloidal Fe is high
      zval1 = zval1 + wombat%kagg_col * now_fecol**4 / (now_fecol**4 + wombat%kagg_kcol**4)
      ! Colloidal shunt associated with big particles (Tagliabue et al., 2023)
      feagg1 = 1.37
      feagg2 = 1.94
      zval2 = (( shear*2.0 + feagg1)*ldet_mmolm3 + feagg2*ldet_mmolm3 ) * wombat%kcoag_dfe
      if (.not. do_colloidal_shunt) then
        ! fecol = 0
        k_fecoag2safe = 0.0
        k_fecoag2lafe = 0.0
        fecoag2safe_offset = 0.0
        fecoag2lafe_offset = 0.0

      ! Semi-implicit handling of each part of fecol = max(0.1*fe, fe-fe3sol), which is
      ! piecewise-linear in fe
      else if ((1. - wombat%fecolminfrac) * fe_umolm3 <= fe3sol) then
        ! fecol = 0.1*fe (floor regime): purely proportional to fe, no offset
        k_fecoag2safe = wombat%fecolminfrac * zval1
        k_fecoag2lafe = wombat%fecolminfrac * zval2
        fecoag2safe_offset = 0.0
        fecoag2lafe_offset = 0.0
      else
        ! fecol = fe - fe3sol (excess-over-solubility regime)
        k_fecoag2safe = zval1
        k_fecoag2lafe = zval2
        fecoag2safe_offset = zval1 * fe3sol * umol_m3_to_mol_kg
        fecoag2lafe_offset = zval2 * fe3sol * umol_m3_to_mol_kg
      endif

      ! dissolution of Fe from authigenic particles back to dissolved phase
      now_safediss = wombat%ksafe_dfe * safe_p
      now_lafediss = wombat%klafe_dfe * lafe_p

      ! Convert the terms back to mol/kg
      now_fescasafe = now_fescasafe * umol_m3_to_mol_kg
      now_fescalafe = now_fescalafe * umol_m3_to_mol_kg
      now_feIII = now_feIII * umol_m3_to_mol_kg
      now_felig = now_felig * umol_m3_to_mol_kg
      now_ligK = now_ligK * 1e9 ! PJB: convert back to L/mol
      now_fecol = now_fecol * umol_m3_to_mol_kg


      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !  [Step 11] Silicic acid chemistry and biogenic silica dissolution     !
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!

      ! Solve for the equilibrium of silicic acid (Si(OH)4) in seawater
      ! Do so via first-principles thermodynamics, where
      ! K(T,P) = y * m(eq) / ( a(H2O)**2 )
        ! 1. K(T,P0) is the thermodynamic equilibrium constant
        ! 2. gamma0 is the activity coefficient of neutral H4Si(OH)4 in seawater
        ! 3. alphaH2O is the activity of water in seawater and ~ 0.999
        ! 4. deltaV0 is the change in standard partial molar volume of adding
        !    Si(OH)4 to seawater from amorphorus silica
        ! 5. spmvcorrect is the pressure correction. The P-dependence follows the
        !    HKF/SUPCRT approach using standard partial molal volumes
        ! 6. sileqc is the equilibrium molality of Si(OH)4 in seawater (mol/kg)
        !    accounting for temperature, salinity and pressure effects
      zval = max(273.15, Temp(i,j,k) + 273.15)  ! temperature in Kelvin
      K_am_silica = 10**( -8.476 - 485.24/zval - 2.268e-6*zval*zval + 3.068 * log10(zval) ) ! Gunnarsson & Arnorsson (2000)
      gamma0 = 1.0 + 0.0053 * Salt(i,j,k) - 0.000034 * Salt(i,j,k)**2 ! Savenko 2014 Oceanology
      alphaH2O = 0.999  ! activity of water in seawater (from TEOS-10)
      deltaV0 = -9.0 * 1e-6 ! m3/mol, (Willey 1982 Geochim. et Cosmochim. Acta) (also see Loucaides et al., 2012 Mar. Chem.)
      spmvcorrect = exp( -deltaV0/(Rgas * zval) * wombat%zm(i,j,k) * 1.0e4 ) ! 1.0e4 converts dbar to Pa
      wombat%sileqc(i,j,k) = (K_am_silica * spmvcorrect) * alphaH2O**2.0 / gamma0 ! mol/kg

      ! Dissolution of biogenic silica into silicic acid
        ! 1. Temperature effect
        !    - activation energy of 58 kJ/mol (Kamatani 1982 Marine Biology)
        !    - Kamatani (1982) measure dissolution rates (K, hr-1) dependent on temperature (T, ºC)
        !      according to ln(K) = alpha + 0.0833*T, where alpha is ~-8 to -10.
        !    - Greenwood et al. (2005) finds dissolution rates [1/s] at a given temperature
        !      equal to exp(20 - 10050/T), with T in Kelvin (Figure 4). But these T are too high.
        !    We use Kamatani (1982):
        disssi_temp = exp(wombat%bsi_alpha + 0.0833*Temp(i,j,k)) / 3600.0 ! [1/s]
        ! 2. Undersaturation term
        !    - see Eq. 2.13 and fits of this equation to ocean data in Figures 3.20 and 3.21 in
        !      Rickert, D., Dissolution kinetics of biogenic silica in marine environments, Ber. Polarforsch., 351, 2000.
        !    - From Van Cappellen et al., (2002) Global Biogeochemical Cycles:
        !      "Detailed kinetic studies of biogenic silica dissolution conducted in flow-through reactors
        !       demonstrate that at very high degrees of undersaturation the dissolution kinetics switch
        !       from a linear dependence on the degree of undersaturation to an exponential one [Van Cappellen
        !       and Qiu, 1997b; Rickert, 2000]."
        !    - However, we apply an exponent of 1 because on acid-cleaned silica, the dissolution proceeds with
        !      undersaturation linearly (Rickert 2000 - Table 3.4). This is thermodynamically defendable.
      disssi_usat = (1 - min(1.0, sil_p / wombat%sileqc(i,j,k)) )
      ! 3. Bio-interference term?
        !    - "The removal of organic or inorganic coatings enhance the reactivity by at least an order of magnitude."
        !      Ricket et al., 2002 Geochim. et Cosmochim. Acta
        !    - Diatom frustule dissolution increased by order of magnitude with bacteria (Bidle & Azam 1999 Nature)
        !    - During a bloom off Monterey Bay, anti-biotics decreased dissolution by ~50% (Bidle et al., 2003 Limnol. Oceanogr.)
      disssi_bact = 1.0 + wombat%bsi_fbac * ((sdet_mmolm3 + ldet_mmolm3) / ( sdet_mmolm3 + ldet_mmolm3 + wombat%bsi_kbac ))
        ! 4. Dissolution rate of biogenic silica (/s) composed of the above terms
      now_disssi = disssi_temp * disssi_usat * disssi_bact

      ! Biogenic silica dissolution
      now_bsidiss = now_disssi * ldetsi_p ! [mol/kg/s]


      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !  [Step 12] Mortality terms (note that quadratics are implicit)        !
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!

      ! Linear mortality terms
      now_phymorl = wombat%phylmor * fbc * phy_p ! [molC/kg/s]
      now_diamorl = wombat%dialmor * fbc * dia_p ! [molC/kg/s]
      now_zoomorl = wombat%zoolmor * fbc * zoo_p ! [molC/kg/s]
      now_mesmorl = wombat%meslmor * fbc * mes_p ! [molC/kg/s]


      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !  [Step 13] Zooplankton grazing                                        !
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!

      ! Micro-zooplankton grazing retarded by low oxygen concentrations
      o2lim = max(0.0, min(1.0, 1.0 - exp(-oxy_mmolm3/wombat%zooo2efold)))

      !!!~~~ Zooplankton ~~~!!!
      ! Grazing function ! [1/s]
      ! normalize the prey preference kernal to reflect dietary fractions (Gentleman et al., (2003) DSRII)
      zval = wombat%zprefphy + wombat%zprefdia + wombat%zprefsdet
      if (zval < epsi) then
        now_zooprefphy = 1.0/3.0; now_zooprefdia = 1.0/3.0; now_zooprefsdet = 1.0/3.0
      else
        I_denom = 1.0 / ( wombat%zprefphy + wombat%zprefdia + wombat%zprefsdet )
        now_zooprefphy = wombat%zprefphy * I_denom
        now_zooprefdia = wombat%zprefdia * I_denom
        now_zooprefsdet = wombat%zprefsdet * I_denom
      endif
      ! Gentleman et al. (2003) DSRII
      !   - add a switching component designed to weight the diet towards abundant prey
      !   - see their Eq. 19
      ! Emulates empirical basis of selective feeding on more abundant prey (Kiorboe et al., 2017; L&O)
      !   ... if denominator is zero, then set all preferences to 1/3 (this is a failsafe, but it should not happen)
      wzphy = (now_zooprefphy * phy_mmolm3)**wombat%zoopreyswitch
      wzdia = (now_zooprefdia * dia_mmolm3)**wombat%zoopreyswitch
      wzsdet = (now_zooprefsdet * sdet_mmolm3)**wombat%zoopreyswitch
      I_wzsum = 1.0 / (wzphy + wzdia + wzsdet + epsi)
      now_zooprefphy = wzphy * I_wzsum
      now_zooprefdia = wzdia * I_wzsum
      now_zooprefsdet = wzsdet * I_wzsum
      ! Compute sum of prey-specific Type-III terms to obtain grazing rate [1/s]
      !  - this avoids "perfect substitution" of prey types and aligns with reccommendations of Gentleman et al. (2003)
      Xzoo = (  wombat%zooepsphy * (now_zooprefphy * phy_mmolm3)**2 &
              + wombat%zooepsdia * (now_zooprefdia * dia_mmolm3)**2 &
              + wombat%zooepssdet * (now_zooprefsdet * sdet_mmolm3)**2)
            ! Oxygen limitation term reducing zooplankton grazing pressure in low-oxygen waters
      g_zoo = wombat%zoogmax * fbc * o2lim * Xzoo / (wombat%zoogmax * fbc + Xzoo)

      ! Grazing, egestion, excretion and assimilation
      if (Xzoo>epsi) then
        I_Xzoo = 1.0 / Xzoo
        ! find "apparent" community epsilon (prey capture rate coefficient)
        now_zooeps = Xzoo / ( (now_zooprefphy * phy_mmolm3)**2 &
                                      + (now_zooprefdia * dia_mmolm3)**2 &
                                      + (now_zooprefsdet * sdet_mmolm3)**2 )
        now_zoograzphy = g_zoo * zoo_p * wombat%zooepsphy*(now_zooprefphy*phy_mmolm3)**2 * I_Xzoo ! [molC/kg/s]
        now_zoograzdia = g_zoo * zoo_p * wombat%zooepsdia*(now_zooprefdia*dia_mmolm3)**2 * I_Xzoo ! [molC/kg/s]
        now_zoograzsdet = g_zoo * zoo_p * wombat%zooepssdet*(now_zooprefsdet*sdet_mmolm3)**2 * I_Xzoo ! [molC/kg/s]
      else
        now_zooeps = 0.0
        now_zoograzphy = 0.0
        now_zoograzdia = 0.0
        now_zoograzsdet = 0.0
      endif
      ! We follow Le Mezo & Galbraith (2021) L&O - The fecal iron pump: Global impact of animals on the iron stoichiometry...
      !  - ingestion, assimilation and excretion of carbon and iron by zooplankton are calculated separately
      !  - the idea is to enrich fecal pellets in iron compared to carbon
      now_zooegesphy = now_zoograzphy * (1.0-wombat%zooCingest)
      now_zooegesdia = now_zoograzdia * (1.0-wombat%zooCingest)
      now_zooegessdet = now_zoograzsdet * (1.0-wombat%zooCingest)
      now_zooassiphy = now_zoograzphy * wombat%zooCingest*wombat%zooCassim
      now_zooassidia = now_zoograzdia * wombat%zooCingest*wombat%zooCassim
      now_zooassisdet = now_zoograzsdet * wombat%zooCingest*wombat%zooCassim
      now_zooexcrphy = now_zoograzphy * wombat%zooCingest*(1.0 - wombat%zooCassim)
      now_zooexcrdia = now_zoograzdia * wombat%zooCingest*(1.0 - wombat%zooCassim)
      now_zooexcrsdet = now_zoograzsdet * wombat%zooCingest*(1.0 - wombat%zooCassim)
      zooegesphyfe = now_zoograzphy * phy_Fe2C * (1.0-wombat%zooFeingest)
      zooegesdiafe = now_zoograzdia * dia_Fe2C * (1.0-wombat%zooFeingest)
      zooegessdetfe = now_zoograzsdet * sdet_Fe2C * (1.0-wombat%zooFeingest)
      zooassiphyfe = now_zoograzphy * phy_Fe2C * wombat%zooFeingest*wombat%zooFeassim
      zooassidiafe = now_zoograzdia * dia_Fe2C * wombat%zooFeingest*wombat%zooFeassim
      zooassisdetfe = now_zoograzsdet * sdet_Fe2C * wombat%zooFeingest*wombat%zooFeassim
      zooexcrphyfe = now_zoograzphy * phy_Fe2C * wombat%zooFeingest*(1.0 - wombat%zooFeassim)
      zooexcrdiafe = now_zoograzdia * dia_Fe2C * wombat%zooFeingest*(1.0 - wombat%zooFeassim)
      zooexcrsdetfe = now_zoograzsdet * sdet_Fe2C * wombat%zooFeingest*(1.0 - wombat%zooFeassim)


      ! Meso-zooplankton grazing retarded by low oxygen concentrations
      o2lim = max(0.0, min(1.0, 1.0 - exp(-oxy_mmolm3/wombat%meso2efold)))

      !!!~~~ Mesozooplankton ~~~!!!
      ! Grazing function ! [1/s]
      ! normalize the prey preference kernal to reflect dietary fractions (Gentleman et al., (2003) DSRII)
      zval = wombat%mprefphy + wombat%mprefdia + wombat%mprefsdet + wombat%mprefldet + wombat%mprefzoo
      if (zval < epsi) then
        now_mesprefphy = 1.0/5.0; now_mesprefdia = 1.0/5.0; now_mesprefsdet = 1.0/5.0
        now_mesprefldet = 1.0/5.0; now_mesprefzoo = 1.0/5.0
      else
        I_denom = 1.0 / ( wombat%mprefphy + wombat%mprefdia + wombat%mprefsdet + wombat%mprefldet + wombat%mprefzoo )
        now_mesprefphy = wombat%mprefphy * I_denom
        now_mesprefdia = wombat%mprefdia * I_denom
        now_mesprefsdet = wombat%mprefsdet * I_denom
        now_mesprefldet = wombat%mprefldet * I_denom
        now_mesprefzoo = wombat%mprefzoo * I_denom
      endif
      ! Gentleman et al. (2003) DSRII
      !   - add a switching component designed to weight the diet towards abundant prey
      !   - see their Eq. 19
      ! Emulates empirical basis of selective feeding on more abundant prey (Kiorboe et al., 2017; L&O)
      !   ... if denominator is zero, then set all preferences to 1/3 (this is a failsafe, but it should not happen)
      wzphy = (now_mesprefphy * phy_mmolm3)**wombat%mespreyswitch
      wzdia = (now_mesprefdia * dia_mmolm3)**wombat%mespreyswitch
      wzsdet= (now_mesprefsdet * sdet_mmolm3)**wombat%mespreyswitch
      wzldet= (now_mesprefldet * ldet_mmolm3)**wombat%mespreyswitch
      wzzoo = (now_mesprefzoo * zoo_mmolm3)**wombat%mespreyswitch
      I_wzsum = 1.0 / (wzphy + wzdia + wzsdet + wzldet + wzzoo + epsi)
      now_mesprefphy = wzphy * I_wzsum
      now_mesprefdia = wzdia * I_wzsum
      now_mesprefsdet = wzsdet * I_wzsum
      now_mesprefldet = wzldet * I_wzsum
      now_mesprefzoo = wzzoo * I_wzsum
      ! Compute sum of prey-specific Type-III terms to obtain grazing rate [1/s]
      !  - this avoids "perfect substitution" of prey types and aligns with reccommendations of Gentleman et al. (2003)
      Xmes = (  wombat%mesepsphy * (now_mesprefphy * phy_mmolm3)**2 &
              + wombat%mesepsdia * (now_mesprefdia * dia_mmolm3)**2 &
              + wombat%mesepssdet * (now_mesprefsdet * sdet_mmolm3)**2 &
              + wombat%mesepsldet * (now_mesprefldet * ldet_mmolm3)**2 &
              + wombat%mesepszoo * (now_mesprefzoo * zoo_mmolm3)**2 )
      g_mes = wombat%mesgmax * fbc * o2lim * Xmes / (wombat%mesgmax * fbc + Xmes)

      ! Grazing, egestion, excretion and assimilation
      if (Xmes>epsi) then
        I_Xmes = 1.0 / Xmes
        ! find "apparent" community epsilon (prey capture rate coefficient)
        now_meseps = Xmes / ( (now_mesprefphy * phy_mmolm3)**2 &
                                      + (now_mesprefdia * dia_mmolm3)**2 &
                                      + (now_mesprefsdet * sdet_mmolm3)**2 &
                                      + (now_mesprefldet * ldet_mmolm3)**2 &
                                      + (now_mesprefzoo * zoo_mmolm3)**2 )
        now_mesgrazphy = g_mes * mes_p * wombat%mesepsphy*(now_mesprefphy*phy_mmolm3)**2 * I_Xmes ! [molC/kg/s]
        now_mesgrazdia = g_mes * mes_p * wombat%mesepsdia*(now_mesprefdia*dia_mmolm3)**2 * I_Xmes ! [molC/kg/s]
        now_mesgrazsdet = g_mes * mes_p * wombat%mesepssdet*(now_mesprefsdet*sdet_mmolm3)**2 * I_Xmes ! [molC/kg/s]
        now_mesgrazldet = g_mes * mes_p * wombat%mesepsldet*(now_mesprefldet*ldet_mmolm3)**2 * I_Xmes ! [molC/kg/s]
        now_mesgrazzoo = g_mes * mes_p * wombat%mesepszoo*(now_mesprefzoo*zoo_mmolm3)**2 * I_Xmes ! [molC/kg/s]
      else
        now_meseps = 0.0
        now_mesgrazphy = 0.0
        now_mesgrazdia = 0.0
        now_mesgrazsdet = 0.0
        now_mesgrazldet = 0.0
        now_mesgrazzoo = 0.0
      endif
      ! We follow Le Mezo & Galbraith (2021) L&O - The fecal iron pump: Global impact of animals on the iron stoichiometry...
      !  - ingestion, assimilation and excretion of carbon and iron by zooplankton are calculated separately
      !  - the idea is to enrich fecal pellets in iron compared to carbon
      now_mesegesphy = now_mesgrazphy * (1.0 - wombat%mesCingest)
      now_mesegesdia = now_mesgrazdia * (1.0 - wombat%mesCingest)
      now_mesegessdet = now_mesgrazsdet * (1.0 - wombat%mesCingest)
      now_mesegesldet = now_mesgrazldet * (1.0 - wombat%mesCingest)
      now_mesegeszoo = now_mesgrazzoo * (1.0 - wombat%mesCingest)
      now_mesassiphy = now_mesgrazphy * wombat%mesCingest*wombat%mesCassim
      now_mesassidia = now_mesgrazdia * wombat%mesCingest*wombat%mesCassim
      now_mesassisdet = now_mesgrazsdet * wombat%mesCingest*wombat%mesCassim
      now_mesassildet = now_mesgrazldet * wombat%mesCingest*wombat%mesCassim
      now_mesassizoo = now_mesgrazzoo * wombat%mesCingest*wombat%mesCassim
      now_mesexcrphy = now_mesgrazphy * wombat%mesCingest*(1.0 - wombat%mesCassim)
      now_mesexcrdia = now_mesgrazdia * wombat%mesCingest*(1.0 - wombat%mesCassim)
      now_mesexcrsdet = now_mesgrazsdet * wombat%mesCingest*(1.0 - wombat%mesCassim)
      now_mesexcrldet = now_mesgrazldet * wombat%mesCingest*(1.0 - wombat%mesCassim)
      now_mesexcrzoo = now_mesgrazzoo * wombat%mesCingest*(1.0 - wombat%mesCassim)
      mesegesphyfe = now_mesgrazphy * phy_Fe2C * (1.0-wombat%mesFeingest)
      mesegesdiafe = now_mesgrazdia * dia_Fe2C * (1.0-wombat%mesFeingest)
      mesegessdetfe = now_mesgrazsdet * sdet_Fe2C * (1.0-wombat%mesFeingest)
      mesegesldetfe = now_mesgrazldet * ldet_Fe2C * (1.0-wombat%mesFeingest)
      mesegeszoofe = now_mesgrazzoo * zoo_Fe2C * (1.0-wombat%mesFeingest)
      mesassiphyfe = now_mesgrazphy * phy_Fe2C * wombat%mesFeingest*wombat%mesFeassim
      mesassidiafe = now_mesgrazdia * dia_Fe2C * wombat%mesFeingest*wombat%mesFeassim
      mesassisdetfe = now_mesgrazsdet * sdet_Fe2C * wombat%mesFeingest*wombat%mesFeassim
      mesassildetfe = now_mesgrazldet * ldet_Fe2C * wombat%mesFeingest*wombat%mesFeassim
      mesassizoofe = now_mesgrazzoo * zoo_Fe2C * wombat%mesFeingest*wombat%mesFeassim
      mesexcrphyfe = now_mesgrazphy * phy_Fe2C * wombat%mesFeingest*(1.0 - wombat%mesFeassim)
      mesexcrdiafe = now_mesgrazdia * dia_Fe2C * wombat%mesFeingest*(1.0 - wombat%mesFeassim)
      mesexcrsdetfe = now_mesgrazsdet * sdet_Fe2C * wombat%mesFeingest*(1.0 - wombat%mesFeassim)
      mesexcrldetfe = now_mesgrazldet * ldet_Fe2C * wombat%mesFeingest*(1.0 - wombat%mesFeassim)
      mesexcrzoofe = now_mesgrazzoo * zoo_Fe2C * wombat%mesFeingest*(1.0 - wombat%mesFeassim)


      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !  [Step 14] Implicit nitrogen fixation                                 !
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!

      if (do_nitrogen_fixation) then
        ! Temperature dependent maximum growth rate of Trichodesmium (Jiang et al., 2018)
        if (Temp(i,j,k)>15.8) then
          now_tri_mumax = max(0.0, ( ( -3.99e-4 * Temp(i,j,k)**3.0 ) + &
                                               (  0.02685 * Temp(i,j,k)**2.0 ) + &
                                               ( -0.555 * Temp(i,j,k) ) + 3.633 ) ) / 86400.0
        endif
        ! Nutrient and light limitation terms
        now_tri_lfer = max(0.0, min(1.0, fe_umolm3 / (fe_umolm3 + wombat%trikf)))
        now_tri_lpar = max(0.0, min(1.0, &
                                 1.0 - exp(-wombat%alphabio_tri * wombat%trichlc * wombat%radbio(i,j,k)) &
                                 ))
        ! Nitrogen fixation rate of Trichodesmium
        now_nitrfix = now_tri_mumax * (1.0 - now_phy_lnit) &
                                * min(now_tri_lfer, now_tri_lpar) &
                                * wombat%trin2c * 1e-6  ! 1e-6 scaler to account for biomass in mol/kg
      endif


      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !  [Step 15] Calcium carbonate production and dissolution               !
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!

      if (do_caco3_dynamics) then
        ! PIC:POC ratio is a function of the substrate:inhibitor ratio, which is the
        !  HCO3- to free H+ ions ratio (mol/umol), following Lehmann & Bach (2024).
        !  We also add a T-dependent function to scale down CaCO3 production in waters colder
        !  than 3 degrees C based off the observation of no E hux growth beneath this (Fielding 2013; L&O)
        hco3 = wombat%p_dic(i,j,k,tau) - wombat%co3(i,j,k) - wombat%co2_star(i,j,k)
        now_pic2poc = min(wombat%pic2pocmax, (wombat%f_inorg + 10.0**(min(2.0, -3.0 + 4.31e-6 * &
                                                          hco3 / max(1.0E-09, wombat%htotal(i,j,k))))) * &
                                                       (0.55 + 0.45 * tanh(Temp(i,j,k) - 4.0)) )

        ! The dissolution rate is a function of omegas for calcite and aragonite, as well the
        !  concentration of POC, following Kwon et al., 2024, Science Advances; Table S1, and
        !  we account for the dissolution due to zooplankton grazing on particulates
        now_dissratcal = (wombat%disscal * max(0.0, 1.0 - wombat%omega_cal(i,j,k))**2.2)
        now_dissratara = (wombat%dissara * max(0.0, 1.0 - wombat%omega_ara(i,j,k))**1.5)
        now_dissratpoc = (wombat%dissdet * now_reminrpoc * sdet_mmolm3*sdet_mmolm3)
      else
        now_pic2poc = wombat%f_inorg + 0.025
        now_dissratcal = wombat%caco3lrem
        now_dissratara = 0.0
        now_dissratpoc = 0.0
      endif

      ! wombat%zoodiss and wombat%mesdiss (dissolution of CaCO3 due to grazing) are handled
      ! semi-implicitly. Calculate the semi-implicit rate constants to be applied in the
      ! application of the tracer tendencies (CaCO3 equation).
      k_zoodiss = 0.0
      k_mesdiss = 0.0
      if (sdet_p > epsi) then
        k_zoodiss = max(0.0, now_zoograzsdet * wombat%fgutdiss / sdet_p)
        k_mesdiss = max(0.0, now_mesgrazsdet * wombat%fgutdiss / sdet_p)
      endif


      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !  [Step 16] Chemoautotrophy                                            !
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!

      ! 1. find max growth rate of AOA dependent on temperature (Qin et al., 2015 PNAS)
      aoa_mumax = max(0.2, 0.029 * Temp(i,j,k) - 0.147) / 86400.0
      ! 2. Limitation terms of oxygen and ammonium substrate affecting uptake
      now_aoa_loxy = oxy_mmolm3 / (oxy_mmolm3 + 0.1)
      now_aoa_lnh4 = nh4_mmolm3 / (nh4_mmolm3 + wombat%aoa_knh4)
      aoa_Voxy = oxy_mmolm3 * wombat%aoa_poxy
      aoa_Vnh4 = wombat%aoa_ynh4 * aoa_mumax * now_aoa_lnh4  ! Note: yield * max growth rate = Vmax
      ! 3. Redefine growth rate based on these limitations
      now_aoa_mu = min( (aoa_Voxy/wombat%aoa_yoxy), (aoa_Vnh4/wombat%aoa_ynh4) )

      if (do_anammox) then
        ! Anaerobic ammonium oxidation (anammox)
        now_aox_lnh4 = nh4_mmolm3 / (nh4_mmolm3 + wombat%aox_kn)
        now_aox_mu = wombat%aox_mumax * wombat%bbioh**(Temp(i,j,k)) &
                               * (1.0 - now_aoa_loxy) * now_aox_lnh4
      endif

      ! Chemoautotrophy
      if (nh4_p > epsi) then
        now_ammox = now_aoa_mu * nh4_p * wombat%aoa_ynh4 ! [molNH4/kg/s]
        now_anammox = now_aox_mu * nh4_p ! [molN/kg/s]
      else
        now_ammox = 0.0
        now_anammox = 0.0
      endif


      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !  [Step 17] Tracer tendencies                                          !
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!

      ! Nano-phytoplankton equation (semi-implicit) ! [molC/kg]
      !-----------------------------------------------------------------------
      P_expl = now_phygrow &
             - now_phymorl &
             - now_zoograzphy &
             - now_mesgrazphy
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
                               - ( now_phymorl &
                                 + now_phymorq &
                                 + now_zoograzphy &
                                 + now_mesgrazphy ) * phy_chlc )

      ! Microphytoplankton equation (semi-implicit) ! [molC/kg]
      !-----------------------------------------------------------------------
      P_expl = now_diagrow &
             - now_diamorl &
             - now_zoograzdia &
             - now_mesgrazdia
      ! diamorq is quadratic in dia. The non-implicit factor uses the concentration after
      ! applying the explicit tendencies
      zval1 = max(0.0, (wombat%p_dia(i,j,k,tau) + dtsb * P_expl))
      zval2 = min(0.0, (wombat%p_dia(i,j,k,tau) + dtsb * P_expl))
      k_loss = wombat%diaqmor / mmol_m3_to_mol_kg * zval1
      wombat%p_dia(i,j,k,tau) = zval2 + zval1 / (1.0 + dtsb * k_loss)

      ! Back-calculate diamorq for use below and for diagnostic output
      now_diamorq = k_loss * wombat%p_dia(i,j,k,tau) ! [molC/kg/s]

      ! Microphytoplankton chlorophyll equation ! [molChl/kg]
      !-----------------------------------------------------------------------
      wombat%p_dchl(i,j,k,tau) = wombat%p_dchl(i,j,k,tau) + dtsb * ( &
                                 now_dchl_mu &
                               - ( now_diamorl &
                                 + now_diamorq &
                                 + now_zoograzdia &
                                 + now_mesgrazdia ) * dia_chlc )

      ! Microphytoplankton silicon equation ! [molSi/kg]
      !----------------------------------------------------------------------
      wombat%p_diasi(i,j,k,tau) = wombat%p_diasi(i,j,k,tau) + dtsb * ( &
                                  now_dia_silupt &
                                - ( now_diamorl &
                                  + now_diamorq &
                                  + now_mesgrazdia &
                                  + now_zoograzdia ) * dia_Si2C )

      ! Estimate primary productivity from phytoplankton growth ! [molC/kg/s]
      wombat%rpp3d(i,j,k) = wombat%rpp3d(i,j,k) + dtsb * ( &
                            now_phygrow * now_phy_lnh4 / ( now_phy_lnit + epsi ) &
                          + now_diagrow * now_dia_lnh4 / ( now_dia_lnit + epsi ) )

      ! Net primary productivity (gross PP excluding overflow production) ! [molC/kg/s]
      wombat%npp3d(i,j,k) = wombat%npp3d(i,j,k) + dtsb * ( &
                            now_phygrow + now_diagrow )

      ! Micro-zooplankton equation (semi-implicit) ! [molC/kg]
      !-----------------------------------------------------------------------
      P_expl = now_zooassiphy &
             + now_zooassidia &
             + now_zooassisdet &
             - now_mesgrazzoo &
             - now_zoomorl
      ! zoomorq is quadratic in zoo. The non-implicit factor uses the concentration after
      ! applying the explicit tendencies
      zval1 = max(0.0, (wombat%p_zoo(i,j,k,tau) + dtsb * P_expl))
      zval2 = min(0.0, (wombat%p_zoo(i,j,k,tau) + dtsb * P_expl))
      k_loss = wombat%zooqmor / mmol_m3_to_mol_kg * zval1
      wombat%p_zoo(i,j,k,tau) = zval2 + zval1 / (1.0 + dtsb * k_loss)

      ! Back-calculate zoomorq for use below and for diagnostic output
      now_zoomorq = k_loss * wombat%p_zoo(i,j,k,tau) ! [molC/kg/s]

      ! Micro-zooplankton iron equation ! [molFe/kg]
      !-----------------------------------------------------------------------
      wombat%p_zoofe(i,j,k,tau) = wombat%p_zoofe(i,j,k,tau) + dtsb * ( &
                                  zooassiphyfe &
                                + zooassidiafe &
                                + zooassisdetfe &
                                - ( now_mesgrazzoo &
                                  + now_zoomorl &
                                  + now_zoomorq ) * zoo_Fe2C )

      ! Mesozooplankton equation (semi-implicit) ! [molC/kg]
      !-----------------------------------------------------------------------
      P_expl = now_mesassiphy &
             + now_mesassidia &
             + now_mesassisdet &
             + now_mesassildet &
             + now_mesassizoo &
             - now_mesmorl
      ! mesmorq is quadratic in mes. The non-implicit factor uses the concentration after
      ! applying the explicit tendencies
      zval1 = max(0.0, (wombat%p_mes(i,j,k,tau) + dtsb * P_expl))
      zval2 = min(0.0, (wombat%p_mes(i,j,k,tau) + dtsb * P_expl))
      k_loss = wombat%mesqmor / mmol_m3_to_mol_kg * zval1
      wombat%p_mes(i,j,k,tau) = zval2 + zval1 / (1.0 + dtsb * k_loss)

      ! Back-calculate mesmorq for use below and for diagnostic output
      now_mesmorq = k_loss * wombat%p_mes(i,j,k,tau) ! [molC/kg/s]

      ! Mesozooplankton iron equation ! [molFe/kg]
      !-----------------------------------------------------------------------
      wombat%p_mesfe(i,j,k,tau) = wombat%p_mesfe(i,j,k,tau) + dtsb * ( &
                                  mesassiphyfe &
                                + mesassidiafe &
                                + mesassisdetfe &
                                + mesassildetfe &
                                + mesassizoofe &
                                - ( now_mesmorl &
                                  + now_mesmorq ) * mes_Fe2C )

      ! Estimate secondary productivity from zooplankton growth ! [molC/kg/s]
      wombat%zsp3d(i,j,k) = wombat%zsp3d(i,j,k) + dtsb * ( &
                            now_zooassiphy &
                          + now_zooassidia &
                          + now_zooassisdet &
                          + now_mesassiphy &
                          + now_mesassidia &
                          + now_mesassisdet &
                          + now_mesassildet &
                          + now_mesassizoo )

      ! Small detritus equation (semi-implicit) ! [molC/kg]
      !-----------------------------------------------------------------------
      P_expl = now_zooegesphy &
             + now_zooegesdia &
             + now_zooegessdet &
             + now_phymorq &
             + now_zoomorq &
             - now_zoograzsdet &
             - now_mesgrazsdet
      ! sdetremi is quadratic in sdet. The non-implicit factor uses the concentration after
      ! applying the explicit tendencies
      zval1 = max(0.0, (wombat%p_sdet(i,j,k,tau) + dtsb * P_expl))
      zval2 = min(0.0, (wombat%p_sdet(i,j,k,tau) + dtsb * P_expl))
      k_loss = now_reminrpoc / mmol_m3_to_mol_kg * zval1
      wombat%p_sdet(i,j,k,tau) = zval2 + zval1 / (1.0 + dtsb * k_loss)
      ! Back-calculate sdetremi for use below and for diagnostic output
      now_sdetremi = k_loss * wombat%p_sdet(i,j,k,tau) ! [molC/kg/s]

      ! Small detrital iron equation ! [molFe/kg]
      !-----------------------------------------------------------------------
      P_expl = zooegesphyfe &
             + zooegesdiafe &
             + zooegessdetfe &
             + now_phymorq * phy_Fe2C &
             + now_zoomorq * zoo_Fe2C &
             - ( now_zoograzsdet &
               + now_mesgrazsdet ) * sdet_Fe2C
      zval1 = max(0.0, (wombat%p_sdetfe(i,j,k,tau) + dtsb * P_expl))
      zval2 = min(0.0, (wombat%p_sdetfe(i,j,k,tau) + dtsb * P_expl))
      wombat%p_sdetfe(i,j,k,tau) = zval2 + zval1 / (1.0 + dtsb * k_loss)
      ! Back-calculate sdetferemi for use below and for diagnostic output
      now_sdetferemi = k_loss * wombat%p_sdetfe(i,j,k,tau) ! [molFe/kg/s]

      ! Large detritus equation (semi-implicit) ! [molC/kg]
      !-----------------------------------------------------------------------
      P_expl = now_mesegesphy &
             + now_mesegesdia &
             + now_mesegessdet &
             + now_mesegesldet &
             + now_mesegeszoo &
             + now_diamorq &
             + now_mesmorq &
             - now_mesgrazldet
      ! ldetremi is quadratic in ldet. The non-implicit factor uses the concentration after
      ! applying the explicit tendencies
      zval1 = max(0.0, (wombat%p_ldet(i,j,k,tau) + dtsb * P_expl))
      zval2 = min(0.0, (wombat%p_ldet(i,j,k,tau) + dtsb * P_expl))
      k_loss = now_reminrpoc / mmol_m3_to_mol_kg * zval1
      wombat%p_ldet(i,j,k,tau) = zval2 + zval1 / (1.0 + dtsb * k_loss)
      ! Back-calculate ldetremi for use below and for diagnostic output
      now_ldetremi = k_loss * wombat%p_ldet(i,j,k,tau) ! [molC/kg/s]

      ! Compact, fast sinking detrital iron equation ! [molFe/kg]
      !-----------------------------------------------------------------------
      P_expl = mesegesphyfe &
             + mesegesdiafe &
             + mesegessdetfe &
             + mesegesldetfe &
             + mesegeszoofe &
             + now_diamorq * dia_Fe2C &
             + now_mesmorq * mes_Fe2C &
             - now_mesgrazldet * ldet_Fe2C
      zval1 = max(0.0, (wombat%p_ldetfe(i,j,k,tau) + dtsb * P_expl))
      zval2 = min(0.0, (wombat%p_ldetfe(i,j,k,tau) + dtsb * P_expl))
      wombat%p_ldetfe(i,j,k,tau) = zval2 + zval1 / (1.0 + dtsb * k_loss)
      ! Back-calculate ldetferemi for use below and for diagnostic output
      now_ldetferemi = k_loss * wombat%p_ldetfe(i,j,k,tau) ! [molFe/kg/s]

      ! Compact, fast sinking detrital silicon equation ! [molSi/kg]
      !   Copepod egestion (fecal pellets) represented 42-107% of biogenic silica export at
      !   100 metres in the spring bloom at the Antarctic Polar Front [Dagg et al., 2003 DSRII]
      !   All mesozooplankton grazing on diatoms goes to egestion, no dissolution and no assimilation
      !----------------------------------------------------------------------
      wombat%p_ldetsi(i,j,k,tau) = wombat%p_ldetsi(i,j,k,tau) + dtsb * ( &
                                   ( now_diamorq &
                                   + now_mesgrazdia ) * dia_Si2C &
                                   - now_bsidiss )

      ! Dissolved organic carbon equation (semi-implicit) ! [molC/kg]
      !-----------------------------------------------------------------------
      P_expl = now_sdetremi &
             + now_ldetremi &
             + now_phymorl &
             + now_diamorl &
             + now_zoomorl &
             + now_mesmorl &
             + now_phydoc &
             + now_diadoc &
             + ( now_zooexcrphy &
             + now_zooexcrdia &
             + now_zooexcrsdet ) * wombat%zooexcrdom &
             + ( now_mesexcrphy &
             + now_mesexcrdia &
             + now_mesexcrsdet &
             + now_mesexcrldet &
             + now_mesexcrzoo ) * wombat%mesexcrdom
      ! docremi is quadratic in doc. The non-implicit factor uses the concentration after
      ! applying the explicit tendencies
      zval1 = max(0.0, (wombat%p_doc(i,j,k,tau) + dtsb * P_expl))
      zval2 = min(0.0, (wombat%p_doc(i,j,k,tau) + dtsb * P_expl))
      k_loss = now_reminrdoc / mmol_m3_to_mol_kg * zval1
      wombat%p_doc(i,j,k,tau) = zval2 + zval1 / (1.0 + dtsb * k_loss)

      ! Back-calculate docremi for use below and for diagnostic output
      now_docremi = k_loss * wombat%p_doc(i,j,k,tau) ! [molC/kg/s]

      ! Nitrate equation ! [molN/kg]
      !----------------------------------------------------------------------
      wombat%p_no3(i,j,k,tau) = wombat%p_no3(i,j,k,tau) + dtsb * ( &
                                now_ammox ) &
                              - dtsb * 16./122. * ( &
                                now_phygrow * now_phy_lno3 / ( now_phy_lnit + epsi ) &
                              + now_diagrow * now_dia_lno3 / ( now_dia_lnit + epsi ) )

      ! Ammonium equation ! [molN/kg]
      !----------------------------------------------------------------------
      wombat%p_nh4(i,j,k,tau) = wombat%p_nh4(i,j,k,tau) - dtsb * ( &
                                now_ammox + now_anammox ) &
                              + dtsb * 16./122. * ( &
                                now_phymorl &
                              + now_diamorl &
                              + now_zoomorl &
                              + now_mesmorl &
                              + now_sdetremi &
                              + now_ldetremi &
                              + ( now_zooexcrphy &
                                + now_zooexcrdia &
                                + now_zooexcrsdet )  &
                              + ( now_mesexcrphy &
                                + now_mesexcrdia &
                                + now_mesexcrsdet &
                                + now_mesexcrldet &
                                + now_mesexcrzoo ) &
                              - now_phygrow * now_phy_lnh4 / ( now_phy_lnit + epsi ) &
                              - now_diagrow * now_dia_lnh4 / ( now_dia_lnit + epsi ) )
      if (do_nitrogen_fixation) &
        wombat%p_nh4(i,j,k,tau) = wombat%p_nh4(i,j,k,tau) + dtsb * now_nitrfix

      ! Silicic acid equation ! [molSi/kg]
      !   Microzooplankton grazing on diatoms produces clean, small, largely suspended
      !   pieces of biogenic silica prone to rapid dissolution [Krause et al., 2010 L&O]
      !----------------------------------------------------------------------
      wombat%p_sil(i,j,k,tau) = wombat%p_sil(i,j,k,tau) + dtsb * ( &
                                now_diamorl * dia_Si2C &
                              + now_zoograzdia * dia_Si2C &
                              + now_bsidiss &
                              - now_dia_silupt )

      ! Oxygen equation ! [molO2/kg]
      !-----------------------------------------------------------------------
      if (wombat%p_o2(i,j,k,tau) > epsi) &
        wombat%p_o2(i,j,k,tau) = wombat%p_o2(i,j,k,tau) - 132./122. * dtsb * ( &
                                 ( now_zooexcrphy &
                                 + now_zooexcrdia &
                                 + now_zooexcrsdet ) * (1.0-wombat%zooexcrdom) &
                               + ( now_mesexcrphy &
                                 + now_mesexcrdia &
                                 + now_mesexcrsdet &
                                 + now_mesexcrldet &
                                 + now_mesexcrzoo ) * (1.0-wombat%mesexcrdom) &
                               + now_docremi ) &
                               - dtsb * ( now_ammox * wombat%aoa_yoxy/wombat%aoa_ynh4 )
      wombat%p_o2(i,j,k,tau) = wombat%p_o2(i,j,k,tau) + dtsb * ( &
                               ( now_phygrow * now_phy_lno3 / ( now_phy_lnit + epsi ) &
                               + now_diagrow * now_dia_lno3 / ( now_dia_lnit + epsi ) ) * 164./122. &
                             + ( now_phygrow * now_phy_lnh4 / ( now_phy_lnit + epsi ) &
                               + now_diagrow * now_dia_lnh4 / ( now_dia_lnit + epsi ) ) * 132./122. &
                             + ( now_phydoc + now_diadoc ) * 132./122. )

      ! Equation for CaCO3 (semi-implicit) ! [molCaCO3/kg]
      !-----------------------------------------------------------------------
      P_expl = ( now_phymorq &
               + now_zoomorq ) * now_pic2poc &
             + ( now_zoograzphy &
               + now_mesgrazphy &
               + now_mesgrazzoo ) * (1. - wombat%fgutdiss) * now_pic2poc
      ! zoodiss, mesdiss, caldiss, aradiss and pocdiss are linear in caco3.
      k_loss = now_dissratcal &
             + now_dissratara &
             + now_dissratpoc &
             + k_zoodiss &
             + k_mesdiss
      zval1 = max(0.0, (wombat%p_caco3(i,j,k,tau) + dtsb * P_expl))
      zval2 = min(0.0, (wombat%p_caco3(i,j,k,tau) + dtsb * P_expl))
      zval = zval1 / (1.0 + dtsb * k_loss)
      wombat%p_caco3(i,j,k,tau) = zval2 + zval

      ! Back-calculate the dissolution terms for use below and diagnostic output
      now_zoodiss = k_zoodiss * zval
      now_mesdiss = k_mesdiss * zval
      now_caldiss = now_dissratcal * zval
      now_aradiss = now_dissratara * zval
      now_pocdiss = now_dissratpoc * zval

      ! Equation for DIC ! [molC/kg]
      !-----------------------------------------------------------------------
      ddic = ( now_zooexcrphy &
             + now_zooexcrdia &
             + now_zooexcrsdet ) * (1.0-wombat%zooexcrdom) &
           + ( now_mesexcrphy &
             + now_mesexcrdia &
             + now_mesexcrsdet &
             + now_mesexcrldet &
             + now_mesexcrzoo ) * (1.0-wombat%mesexcrdom) &
           + now_docremi &
           - now_phygrow &
           - now_diagrow &
           - now_phydoc &
           - now_diadoc
      dcaco3 = ( ( now_zoograzphy &
                 + now_mesgrazphy &
                 + now_mesgrazzoo ) * (1.0-wombat%fgutdiss) &
               + now_phymorq &
               + now_zoomorq ) * now_pic2poc &
             - now_zoodiss &
             - now_mesdiss &
             - now_caldiss &
             - now_aradiss &
             - now_pocdiss
      wombat%p_dic(i,j,k,tau) = wombat%p_dic(i,j,k,tau) + dtsb * ( ddic - dcaco3 )

      ! Equation for DICr ! [molC/kg]
      !-----------------------------------------------------------------------
      if (do_tracer_dicr) then
        wombat%p_dicr(i,j,k,tau) = wombat%p_dicr(i,j,k,tau) + dtsb * ( ddic - dcaco3 )
      endif


      ! Equation for ALK ! [molC/kg]
      !-----------------------------------------------------------------------
      wombat%p_alk(i,j,k,tau) = wombat%p_alk(i,j,k,tau) + dtsb * 16.0/122.0 * ( &
                                now_phygrow * now_phy_lno3 / ( now_phy_lnit + epsi ) &
                              + now_diagrow * now_dia_lno3 / ( now_dia_lnit + epsi ) &
                              - now_phygrow * now_phy_lnh4 / ( now_phy_lnit + epsi ) &
                              - now_diagrow * now_dia_lnh4 / ( now_dia_lnit + epsi ) &
                              + now_phymorl &
                              + now_diamorl &
                              + now_zoomorl &
                              + now_mesmorl &
                              + now_sdetremi &
                              + now_ldetremi &
                              + ( now_zooexcrphy &
                                + now_zooexcrdia &
                                + now_zooexcrsdet ) &
                              + ( now_mesexcrphy &
                                + now_mesexcrdia &
                                + now_mesexcrsdet &
                                + now_mesexcrldet &
                                + now_mesexcrzoo ) ) &
                              - dtsb * ( 2.0 * now_ammox + now_anammox ) &
                              - dtsb * 2.0 * ( dcaco3 )
      if (do_nitrogen_fixation) &
        wombat%p_alk(i,j,k,tau) = wombat%p_alk(i,j,k,tau) + dtsb * now_nitrfix


      ! Equation for dissolved iron (semi-implicit) ! [molFe/kg]
      !----------------------------------------------------------------------
      P_expl = now_sdetferemi &
             + now_ldetferemi &
             + now_phymorl * phy_Fe2C &
             + now_diamorl * dia_Fe2C &
             + now_zoomorl * zoo_Fe2C &
             + now_mesmorl * mes_Fe2C &
             + zooexcrphyfe &
             + zooexcrdiafe &
             + zooexcrsdetfe &
             + mesexcrphyfe &
             + mesexcrdiafe &
             + mesexcrsdetfe &
             + mesexcrldetfe &
             + mesexcrzoofe &
             + now_safediss &
             + now_lafediss &
             - now_fescasafe &
             - now_fescalafe &
             + fecoag2safe_offset &
             + fecoag2lafe_offset
      ! Unlike in other semi-implicit equations, these use the pre-update fe concentration for
      ! the non-implicit factors, not the concentration after applying the explicit tendencies.
      k_loss = k_fecoag2safe + k_fecoag2lafe + k_phydfeupt + k_diadfeupt
      wombat%p_fe(i,j,k,tau) = (wombat%p_fe(i,j,k,tau) + dtsb * P_expl) / (1.0 + dtsb * k_loss)
      ! Back-calculate fecoag2safe, fecoag2lafe, phy_dfeupt and dia_dfeupt (used below by the
      ! phyfe, diafe, safe and lafe equations, and for diagnostic output) using the new p_fe so
      ! they stay consistent with what was actually removed from fe
      now_fecoag2safe = k_fecoag2safe * wombat%p_fe(i,j,k,tau) - fecoag2safe_offset
      now_fecoag2lafe = k_fecoag2lafe * wombat%p_fe(i,j,k,tau) - fecoag2lafe_offset
      now_phy_dfeupt = k_phydfeupt * wombat%p_fe(i,j,k,tau)
      now_dia_dfeupt = k_diadfeupt * wombat%p_fe(i,j,k,tau)

      ! Phytoplankton iron equation ! [molFe/kg]
      !-----------------------------------------------------------------------
      wombat%p_phyfe(i,j,k,tau) = wombat%p_phyfe(i,j,k,tau) + dtsb * ( &
                                  now_phy_dfeupt &
                                - ( now_phymorl &
                                  + now_phymorq &
                                  + now_zoograzphy &
                                  + now_mesgrazphy ) * phy_Fe2C )

      ! Microphytoplankton iron equation ! [molFe/kg]
      !-----------------------------------------------------------------------
      wombat%p_diafe(i,j,k,tau) = wombat%p_diafe(i,j,k,tau) + dtsb * ( &
                                  now_dia_dfeupt &
                                - ( now_diamorl &
                                  + now_diamorq &
                                  + now_zoograzdia &
                                  + now_mesgrazdia ) * dia_Fe2C )

      ! Collect dFe sources and sinks for diagnostic output
      wombat%fesources(i,j,k) = wombat%fesources(i,j,k) + dtsb * ( &
                                now_sdetferemi &
                              + now_ldetferemi &
                              + now_zoomorl * zoo_Fe2C &
                              + now_mesmorl * mes_Fe2C &
                              + zooexcrphyfe &
                              + zooexcrdiafe &
                              + zooexcrsdetfe &
                              + mesexcrphyfe &
                              + mesexcrdiafe &
                              + mesexcrsdetfe &
                              + mesexcrldetfe &
                              + mesexcrzoofe &
                              + now_phymorl * phy_Fe2C &
                              + now_diamorl * dia_Fe2C &
                              + now_safediss &
                              + now_lafediss)
      wombat%fesinks(i,j,k) = wombat%fesinks(i,j,k) + dtsb * ( &
                              now_phy_dfeupt &
                            + now_dia_dfeupt &
                            + now_fescasafe &
                            + now_fescalafe &
                            + now_fecoag2safe &
                            + now_fecoag2lafe)

      ! Equation for small authigenic iron (oxyhydroxide) ! [molFe/kg]
      !----------------------------------------------------------------------
      wombat%p_safe(i,j,k,tau) = wombat%p_safe(i,j,k,tau) + dtsb * ( &
                                 now_fecoag2safe &
                               + now_fescasafe &
                               - now_safediss )

      ! Equation for large authigenic iron (oxyhydroxide) ! [molFe/kg]
      !----------------------------------------------------------------------
      wombat%p_lafe(i,j,k,tau) = wombat%p_lafe(i,j,k,tau) + dtsb * ( &
                                 now_fecoag2lafe &
                               + now_fescalafe &
                               - now_lafediss )


      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !  [Step 18] Check for conservation of mass by ecosystem component      !
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!
      !-----------------------------------------------------------------------!

      n_pools(2) = wombat%p_no3(i,j,k,tau) + wombat%p_nh4(i,j,k,tau) + ( &
                   wombat%p_phy(i,j,k,tau) + wombat%p_sdet(i,j,k,tau) + wombat%p_ldet(i,j,k,tau) &
                 + wombat%p_zoo(i,j,k,tau) + wombat%p_mes(i,j,k,tau) + wombat%p_dia(i,j,k,tau) ) * 16/122.0
      c_pools(2) = wombat%p_dic(i,j,k,tau) + wombat%p_phy(i,j,k,tau) + wombat%p_sdet(i,j,k,tau) + &
                 + wombat%p_ldet(i,j,k,tau) + wombat%p_zoo(i,j,k,tau) + wombat%p_mes(i,j,k,tau) + &
                 + wombat%p_caco3(i,j,k,tau) + wombat%p_dia(i,j,k,tau) + wombat%p_doc(i,j,k,tau)
      si_pools(2) = wombat%p_sil(i,j,k,tau) + wombat%p_diasi(i,j,k,tau) + wombat%p_ldetsi(i,j,k,tau)
      fe_pools(2) = wombat%p_fe(i,j,k,tau) + wombat%p_safe(i,j,k,tau) + wombat%p_lafe(i,j,k,tau) &
                  + wombat%p_phyfe(i,j,k,tau) + wombat%p_diafe(i,j,k,tau) + wombat%p_zoofe(i,j,k,tau) &
                  + wombat%p_mesfe(i,j,k,tau) + wombat%p_sdetfe(i,j,k,tau) + wombat%p_ldetfe(i,j,k,tau)

      if (tn>1) then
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
            print *, "       NH4 (molNH4/kg) =", wombat%p_nh4(i,j,k,tau)
            print *, "       PHY (molN/kg) =", wombat%p_phy(i,j,k,tau) * 16.0 / 122.0
            print *, "       DIA (molN/kg) =", wombat%p_dia(i,j,k,tau) * 16.0 / 122.0
            print *, "       ZOO (molN/kg) =", wombat%p_zoo(i,j,k,tau) * 16.0 / 122.0
            print *, "       MES (molN/kg) =", wombat%p_mes(i,j,k,tau) * 16.0 / 122.0
            print *, "       sDET (molN/kg) =", wombat%p_sdet(i,j,k,tau) * 16.0 / 122.0
            print *, "       lDET (molN/kg) =", wombat%p_ldet(i,j,k,tau) * 16.0 / 122.0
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
            print *, "       DIA (molC/kg) =", wombat%p_dia(i,j,k,tau)
            print *, "       ZOO (molC/kg) =", wombat%p_zoo(i,j,k,tau)
            print *, "       MES (molC/kg) =", wombat%p_mes(i,j,k,tau)
            print *, "       sDET (molC/kg) =", wombat%p_sdet(i,j,k,tau)
            print *, "       lDET (molC/kg) =", wombat%p_ldet(i,j,k,tau)
            print *, "       DOC (molC/kg) =", wombat%p_doc(i,j,k,tau)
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
        if (do_check_si_conserve) then
          if (abs(si_pools(2) - si_pools(1))>1e-16) then
            print *, "--------------------------------------------"
            print *, trim(error_header) // " Ecosystem model is not conserving silicon"
            print *, "       Longitude index =", i
            print *, "       Latitude index =", j
            print *, "       Depth index and value =", k, wombat%zm(i,j,k)
            print *, "       Nested timestep number =", tn
            print *, " "
            print *, "       Biological Si budget (molSi/kg) at two timesteps =", si_pools(1), si_pools(2)
            print *, "       Difference in budget between timesteps =", si_pools(2) - si_pools(1)
            print *, " "
            print *, "       SIL (molSi/kg) =", wombat%p_sil(i,j,k,tau)
            print *, "       DIASI (molSi/kg) =", wombat%p_diasi(i,j,k,tau)
            print *, "       ldetSI (molSi/kg) =", wombat%p_ldetsi(i,j,k,tau)
            print *, "       Temp =", Temp(i,j,k)
            print *, "       Salt =", Salt(i,j,k)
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
            print *, "       Fe budget (molFe/kg) at two timesteps =", fe_pools(1), fe_pools(2)
            print *, "       Difference in budget between timesteps =", fe_pools(2) - fe_pools(1)
            print *, " "
            print *, "       dFE (molFe/kg) =", wombat%p_fe(i,j,k,tau)
            print *, "       sAFe (molFe/kg) =", wombat%p_safe(i,j,k,tau)
            print *, "       lAFe (molFe/kg) =", wombat%p_lafe(i,j,k,tau)
            print *, "       PHY-Fe (molFe/kg) =", wombat%p_phyfe(i,j,k,tau)
            print *, "       DIA-Fe (molFe/kg) =", wombat%p_diafe(i,j,k,tau)
            print *, "       ZOO-Fe (molFe/kg) =", wombat%p_zoofe(i,j,k,tau)
            print *, "       MES-Fe (molFe/kg) =", wombat%p_mesfe(i,j,k,tau)
            print *, "       sDET-Fe (molFe/kg) =", wombat%p_sdetfe(i,j,k,tau)
            print *, "       ldet-Fe (molFe/kg) =", wombat%p_ldetfe(i,j,k,tau)
            print *, " "
            print *, "--------------------------------------------"
            call mpp_error(FATAL, trim(error_header) // " Terminating run due to non-conservation of tracer")
          endif
        endif
      endif

      ! Integrate each diagnostic once, after the tracer updates for this substep.
      wombat%phy_kni(i,j,k) = wombat%phy_kni(i,j,k) + dtsb * now_phy_kni
      wombat%phy_kfe(i,j,k) = wombat%phy_kfe(i,j,k) + dtsb * now_phy_kfe
      wombat%phy_lnh4(i,j,k) = wombat%phy_lnh4(i,j,k) + dtsb * now_phy_lnh4
      wombat%phy_lno3(i,j,k) = wombat%phy_lno3(i,j,k) + dtsb * now_phy_lno3
      wombat%phy_lnit(i,j,k) = wombat%phy_lnit(i,j,k) + dtsb * now_phy_lnit
      wombat%phy_lfer(i,j,k) = wombat%phy_lfer(i,j,k) + dtsb * now_phy_lfer
      wombat%dia_kni(i,j,k) = wombat%dia_kni(i,j,k) + dtsb * now_dia_kni
      wombat%dia_kfe(i,j,k) = wombat%dia_kfe(i,j,k) + dtsb * now_dia_kfe
      wombat%dia_ksi(i,j,k) = wombat%dia_ksi(i,j,k) + dtsb * now_dia_ksi
      wombat%dia_lnh4(i,j,k) = wombat%dia_lnh4(i,j,k) + dtsb * now_dia_lnh4
      wombat%dia_lno3(i,j,k) = wombat%dia_lno3(i,j,k) + dtsb * now_dia_lno3
      wombat%dia_lnit(i,j,k) = wombat%dia_lnit(i,j,k) + dtsb * now_dia_lnit
      wombat%dia_lfer(i,j,k) = wombat%dia_lfer(i,j,k) + dtsb * now_dia_lfer
      wombat%dia_lsil(i,j,k) = wombat%dia_lsil(i,j,k) + dtsb * now_dia_lsil
      wombat%reminrpoc(i,j,k) = wombat%reminrpoc(i,j,k) + dtsb * now_reminrpoc
      wombat%reminrdoc(i,j,k) = wombat%reminrdoc(i,j,k) + dtsb * now_reminrdoc
      wombat%phy_lpar(i,j,k) = wombat%phy_lpar(i,j,k) + dtsb * now_phy_lpar
      wombat%dia_lpar(i,j,k) = wombat%dia_lpar(i,j,k) + dtsb * now_dia_lpar
      wombat%phy_mu(i,j,k) = wombat%phy_mu(i,j,k) + dtsb * now_phy_mu
      wombat%dia_mu(i,j,k) = wombat%dia_mu(i,j,k) + dtsb * now_dia_mu
      wombat%phygrow(i,j,k) = wombat%phygrow(i,j,k) + dtsb * now_phygrow
      wombat%diagrow(i,j,k) = wombat%diagrow(i,j,k) + dtsb * now_diagrow
      wombat%phydoc(i,j,k) = wombat%phydoc(i,j,k) + dtsb * now_phydoc
      wombat%diadoc(i,j,k) = wombat%diadoc(i,j,k) + dtsb * now_diadoc
      wombat%pchl_mu(i,j,k) = wombat%pchl_mu(i,j,k) + dtsb * now_pchl_mu
      wombat%dchl_mu(i,j,k) = wombat%dchl_mu(i,j,k) + dtsb * now_dchl_mu
      wombat%phy_feupreg(i,j,k) = wombat%phy_feupreg(i,j,k) + dtsb * now_phy_feupreg
      wombat%phy_fedoreg(i,j,k) = wombat%phy_fedoreg(i,j,k) + dtsb * now_phy_fedoreg
      wombat%dia_feupreg(i,j,k) = wombat%dia_feupreg(i,j,k) + dtsb * now_dia_feupreg
      wombat%dia_fedoreg(i,j,k) = wombat%dia_fedoreg(i,j,k) + dtsb * now_dia_fedoreg
      wombat%dia_sidoreg(i,j,k) = wombat%dia_sidoreg(i,j,k) + dtsb * now_dia_sidoreg
      wombat%dia_silupt(i,j,k) = wombat%dia_silupt(i,j,k) + dtsb * now_dia_silupt
      wombat%fecol(i,j,k) = wombat%fecol(i,j,k) + dtsb * now_fecol
      wombat%ligK(i,j,k) = wombat%ligK(i,j,k) + dtsb * now_ligK
      wombat%feIII(i,j,k) = wombat%feIII(i,j,k) + dtsb * now_feIII
      wombat%felig(i,j,k) = wombat%felig(i,j,k) + dtsb * now_felig
      wombat%fescasafe(i,j,k) = wombat%fescasafe(i,j,k) + dtsb * now_fescasafe
      wombat%fescalafe(i,j,k) = wombat%fescalafe(i,j,k) + dtsb * now_fescalafe
      wombat%safediss(i,j,k) = wombat%safediss(i,j,k) + dtsb * now_safediss
      wombat%lafediss(i,j,k) = wombat%lafediss(i,j,k) + dtsb * now_lafediss
      wombat%disssi(i,j,k) = wombat%disssi(i,j,k) + dtsb * now_disssi
      wombat%bsidiss(i,j,k) = wombat%bsidiss(i,j,k) + dtsb * now_bsidiss
      wombat%phymorl(i,j,k) = wombat%phymorl(i,j,k) + dtsb * now_phymorl
      wombat%diamorl(i,j,k) = wombat%diamorl(i,j,k) + dtsb * now_diamorl
      wombat%zoomorl(i,j,k) = wombat%zoomorl(i,j,k) + dtsb * now_zoomorl
      wombat%mesmorl(i,j,k) = wombat%mesmorl(i,j,k) + dtsb * now_mesmorl
      wombat%zooprefphy(i,j,k) = wombat%zooprefphy(i,j,k) + dtsb * now_zooprefphy
      wombat%zooprefdia(i,j,k) = wombat%zooprefdia(i,j,k) + dtsb * now_zooprefdia
      wombat%zooprefsdet(i,j,k) = wombat%zooprefsdet(i,j,k) + dtsb * now_zooprefsdet
      wombat%zooeps(i,j,k) = wombat%zooeps(i,j,k) + dtsb * now_zooeps
      wombat%zoograzphy(i,j,k) = wombat%zoograzphy(i,j,k) + dtsb * now_zoograzphy
      wombat%zoograzdia(i,j,k) = wombat%zoograzdia(i,j,k) + dtsb * now_zoograzdia
      wombat%zoograzsdet(i,j,k) = wombat%zoograzsdet(i,j,k) + dtsb * now_zoograzsdet
      wombat%zooegesphy(i,j,k) = wombat%zooegesphy(i,j,k) + dtsb * now_zooegesphy
      wombat%zooegesdia(i,j,k) = wombat%zooegesdia(i,j,k) + dtsb * now_zooegesdia
      wombat%zooegessdet(i,j,k) = wombat%zooegessdet(i,j,k) + dtsb * now_zooegessdet
      wombat%zooassiphy(i,j,k) = wombat%zooassiphy(i,j,k) + dtsb * now_zooassiphy
      wombat%zooassidia(i,j,k) = wombat%zooassidia(i,j,k) + dtsb * now_zooassidia
      wombat%zooassisdet(i,j,k) = wombat%zooassisdet(i,j,k) + dtsb * now_zooassisdet
      wombat%zooexcrphy(i,j,k) = wombat%zooexcrphy(i,j,k) + dtsb * now_zooexcrphy
      wombat%zooexcrdia(i,j,k) = wombat%zooexcrdia(i,j,k) + dtsb * now_zooexcrdia
      wombat%zooexcrsdet(i,j,k) = wombat%zooexcrsdet(i,j,k) + dtsb * now_zooexcrsdet
      wombat%mesprefphy(i,j,k) = wombat%mesprefphy(i,j,k) + dtsb * now_mesprefphy
      wombat%mesprefdia(i,j,k) = wombat%mesprefdia(i,j,k) + dtsb * now_mesprefdia
      wombat%mesprefsdet(i,j,k) = wombat%mesprefsdet(i,j,k) + dtsb * now_mesprefsdet
      wombat%mesprefldet(i,j,k) = wombat%mesprefldet(i,j,k) + dtsb * now_mesprefldet
      wombat%mesprefzoo(i,j,k) = wombat%mesprefzoo(i,j,k) + dtsb * now_mesprefzoo
      wombat%meseps(i,j,k) = wombat%meseps(i,j,k) + dtsb * now_meseps
      wombat%mesgrazphy(i,j,k) = wombat%mesgrazphy(i,j,k) + dtsb * now_mesgrazphy
      wombat%mesgrazdia(i,j,k) = wombat%mesgrazdia(i,j,k) + dtsb * now_mesgrazdia
      wombat%mesgrazsdet(i,j,k) = wombat%mesgrazsdet(i,j,k) + dtsb * now_mesgrazsdet
      wombat%mesgrazldet(i,j,k) = wombat%mesgrazldet(i,j,k) + dtsb * now_mesgrazldet
      wombat%mesgrazzoo(i,j,k) = wombat%mesgrazzoo(i,j,k) + dtsb * now_mesgrazzoo
      wombat%mesegesphy(i,j,k) = wombat%mesegesphy(i,j,k) + dtsb * now_mesegesphy
      wombat%mesegesdia(i,j,k) = wombat%mesegesdia(i,j,k) + dtsb * now_mesegesdia
      wombat%mesegessdet(i,j,k) = wombat%mesegessdet(i,j,k) + dtsb * now_mesegessdet
      wombat%mesegesldet(i,j,k) = wombat%mesegesldet(i,j,k) + dtsb * now_mesegesldet
      wombat%mesegeszoo(i,j,k) = wombat%mesegeszoo(i,j,k) + dtsb * now_mesegeszoo
      wombat%mesassiphy(i,j,k) = wombat%mesassiphy(i,j,k) + dtsb * now_mesassiphy
      wombat%mesassidia(i,j,k) = wombat%mesassidia(i,j,k) + dtsb * now_mesassidia
      wombat%mesassisdet(i,j,k) = wombat%mesassisdet(i,j,k) + dtsb * now_mesassisdet
      wombat%mesassildet(i,j,k) = wombat%mesassildet(i,j,k) + dtsb * now_mesassildet
      wombat%mesassizoo(i,j,k) = wombat%mesassizoo(i,j,k) + dtsb * now_mesassizoo
      wombat%mesexcrphy(i,j,k) = wombat%mesexcrphy(i,j,k) + dtsb * now_mesexcrphy
      wombat%mesexcrdia(i,j,k) = wombat%mesexcrdia(i,j,k) + dtsb * now_mesexcrdia
      wombat%mesexcrsdet(i,j,k) = wombat%mesexcrsdet(i,j,k) + dtsb * now_mesexcrsdet
      wombat%mesexcrldet(i,j,k) = wombat%mesexcrldet(i,j,k) + dtsb * now_mesexcrldet
      wombat%mesexcrzoo(i,j,k) = wombat%mesexcrzoo(i,j,k) + dtsb * now_mesexcrzoo
      wombat%tri_mumax(i,j,k) = wombat%tri_mumax(i,j,k) + dtsb * now_tri_mumax
      wombat%tri_lfer(i,j,k) = wombat%tri_lfer(i,j,k) + dtsb * now_tri_lfer
      wombat%tri_lpar(i,j,k) = wombat%tri_lpar(i,j,k) + dtsb * now_tri_lpar
      wombat%nitrfix(i,j,k) = wombat%nitrfix(i,j,k) + dtsb * now_nitrfix
      wombat%pic2poc(i,j,k) = wombat%pic2poc(i,j,k) + dtsb * now_pic2poc
      wombat%dissratcal(i,j,k) = wombat%dissratcal(i,j,k) + dtsb * now_dissratcal
      wombat%dissratara(i,j,k) = wombat%dissratara(i,j,k) + dtsb * now_dissratara
      wombat%dissratpoc(i,j,k) = wombat%dissratpoc(i,j,k) + dtsb * now_dissratpoc
      wombat%aoa_loxy(i,j,k) = wombat%aoa_loxy(i,j,k) + dtsb * now_aoa_loxy
      wombat%aoa_lnh4(i,j,k) = wombat%aoa_lnh4(i,j,k) + dtsb * now_aoa_lnh4
      wombat%aoa_mu(i,j,k) = wombat%aoa_mu(i,j,k) + dtsb * now_aoa_mu
      wombat%aox_lnh4(i,j,k) = wombat%aox_lnh4(i,j,k) + dtsb * now_aox_lnh4
      wombat%aox_mu(i,j,k) = wombat%aox_mu(i,j,k) + dtsb * now_aox_mu
      wombat%ammox(i,j,k) = wombat%ammox(i,j,k) + dtsb * now_ammox
      wombat%anammox(i,j,k) = wombat%anammox(i,j,k) + dtsb * now_anammox
      wombat%phymorq(i,j,k) = wombat%phymorq(i,j,k) + dtsb * now_phymorq
      wombat%diamorq(i,j,k) = wombat%diamorq(i,j,k) + dtsb * now_diamorq
      wombat%zoomorq(i,j,k) = wombat%zoomorq(i,j,k) + dtsb * now_zoomorq
      wombat%mesmorq(i,j,k) = wombat%mesmorq(i,j,k) + dtsb * now_mesmorq
      wombat%sdetremi(i,j,k) = wombat%sdetremi(i,j,k) + dtsb * now_sdetremi
      wombat%sdetferemi(i,j,k) = wombat%sdetferemi(i,j,k) + dtsb * now_sdetferemi
      wombat%ldetremi(i,j,k) = wombat%ldetremi(i,j,k) + dtsb * now_ldetremi
      wombat%ldetferemi(i,j,k) = wombat%ldetferemi(i,j,k) + dtsb * now_ldetferemi
      wombat%docremi(i,j,k) = wombat%docremi(i,j,k) + dtsb * now_docremi
      wombat%zoodiss(i,j,k) = wombat%zoodiss(i,j,k) + dtsb * now_zoodiss
      wombat%mesdiss(i,j,k) = wombat%mesdiss(i,j,k) + dtsb * now_mesdiss
      wombat%caldiss(i,j,k) = wombat%caldiss(i,j,k) + dtsb * now_caldiss
      wombat%aradiss(i,j,k) = wombat%aradiss(i,j,k) + dtsb * now_aradiss
      wombat%pocdiss(i,j,k) = wombat%pocdiss(i,j,k) + dtsb * now_pocdiss
      wombat%fecoag2safe(i,j,k) = wombat%fecoag2safe(i,j,k) + dtsb * now_fecoag2safe
      wombat%fecoag2lafe(i,j,k) = wombat%fecoag2lafe(i,j,k) + dtsb * now_fecoag2lafe
      wombat%phy_dfeupt(i,j,k) = wombat%phy_dfeupt(i,j,k) + dtsb * now_phy_dfeupt
      wombat%dia_dfeupt(i,j,k) = wombat%dia_dfeupt(i,j,k) + dtsb * now_dia_dfeupt

      enddo; enddo; enddo
    enddo !} nested timestep (ts_npzd)

    ! Convert time integrals to masked means over the full tracer timestep.
    do k = 1,nk; do j = jsc,jec; do i = isc,iec;
      wombat%npp3d(i,j,k) = rdtts * wombat%npp3d(i,j,k) * grid_tmask(i,j,k) ! [mol/kg/s]
      wombat%rpp3d(i,j,k) = rdtts * wombat%rpp3d(i,j,k) * grid_tmask(i,j,k) ! [mol/kg/s]
      wombat%zsp3d(i,j,k) = rdtts * wombat%zsp3d(i,j,k) * grid_tmask(i,j,k) ! [mol/kg/s]
      wombat%fesources(i,j,k) = rdtts * wombat%fesources(i,j,k) * grid_tmask(i,j,k) ! [mol/kg/s]
      wombat%fesinks(i,j,k) = rdtts * wombat%fesinks(i,j,k) * grid_tmask(i,j,k) ! [mol/kg/s]
      wombat%phy_kni(i,j,k) = rdtts * wombat%phy_kni(i,j,k) * grid_tmask(i,j,k)
      wombat%phy_kfe(i,j,k) = rdtts * wombat%phy_kfe(i,j,k) * grid_tmask(i,j,k)
      wombat%phy_lnh4(i,j,k) = rdtts * wombat%phy_lnh4(i,j,k) * grid_tmask(i,j,k)
      wombat%phy_lno3(i,j,k) = rdtts * wombat%phy_lno3(i,j,k) * grid_tmask(i,j,k)
      wombat%phy_lnit(i,j,k) = rdtts * wombat%phy_lnit(i,j,k) * grid_tmask(i,j,k)
      wombat%phy_lfer(i,j,k) = rdtts * wombat%phy_lfer(i,j,k) * grid_tmask(i,j,k)
      wombat%dia_kni(i,j,k) = rdtts * wombat%dia_kni(i,j,k) * grid_tmask(i,j,k)
      wombat%dia_kfe(i,j,k) = rdtts * wombat%dia_kfe(i,j,k) * grid_tmask(i,j,k)
      wombat%dia_ksi(i,j,k) = rdtts * wombat%dia_ksi(i,j,k) * grid_tmask(i,j,k)
      wombat%dia_lnh4(i,j,k) = rdtts * wombat%dia_lnh4(i,j,k) * grid_tmask(i,j,k)
      wombat%dia_lno3(i,j,k) = rdtts * wombat%dia_lno3(i,j,k) * grid_tmask(i,j,k)
      wombat%dia_lnit(i,j,k) = rdtts * wombat%dia_lnit(i,j,k) * grid_tmask(i,j,k)
      wombat%dia_lfer(i,j,k) = rdtts * wombat%dia_lfer(i,j,k) * grid_tmask(i,j,k)
      wombat%dia_lsil(i,j,k) = rdtts * wombat%dia_lsil(i,j,k) * grid_tmask(i,j,k)
      wombat%reminrpoc(i,j,k) = rdtts * wombat%reminrpoc(i,j,k) * grid_tmask(i,j,k)
      wombat%reminrdoc(i,j,k) = rdtts * wombat%reminrdoc(i,j,k) * grid_tmask(i,j,k)
      wombat%phy_lpar(i,j,k) = rdtts * wombat%phy_lpar(i,j,k) * grid_tmask(i,j,k)
      wombat%dia_lpar(i,j,k) = rdtts * wombat%dia_lpar(i,j,k) * grid_tmask(i,j,k)
      wombat%phy_mu(i,j,k) = rdtts * wombat%phy_mu(i,j,k) * grid_tmask(i,j,k)
      wombat%dia_mu(i,j,k) = rdtts * wombat%dia_mu(i,j,k) * grid_tmask(i,j,k)
      wombat%phygrow(i,j,k) = rdtts * wombat%phygrow(i,j,k) * grid_tmask(i,j,k)
      wombat%diagrow(i,j,k) = rdtts * wombat%diagrow(i,j,k) * grid_tmask(i,j,k)
      wombat%phydoc(i,j,k) = rdtts * wombat%phydoc(i,j,k) * grid_tmask(i,j,k)
      wombat%diadoc(i,j,k) = rdtts * wombat%diadoc(i,j,k) * grid_tmask(i,j,k)
      wombat%pchl_mu(i,j,k) = rdtts * wombat%pchl_mu(i,j,k) * grid_tmask(i,j,k)
      wombat%dchl_mu(i,j,k) = rdtts * wombat%dchl_mu(i,j,k) * grid_tmask(i,j,k)
      wombat%phy_feupreg(i,j,k) = rdtts * wombat%phy_feupreg(i,j,k) * grid_tmask(i,j,k)
      wombat%phy_fedoreg(i,j,k) = rdtts * wombat%phy_fedoreg(i,j,k) * grid_tmask(i,j,k)
      wombat%dia_feupreg(i,j,k) = rdtts * wombat%dia_feupreg(i,j,k) * grid_tmask(i,j,k)
      wombat%dia_fedoreg(i,j,k) = rdtts * wombat%dia_fedoreg(i,j,k) * grid_tmask(i,j,k)
      wombat%dia_sidoreg(i,j,k) = rdtts * wombat%dia_sidoreg(i,j,k) * grid_tmask(i,j,k)
      wombat%dia_silupt(i,j,k) = rdtts * wombat%dia_silupt(i,j,k) * grid_tmask(i,j,k)
      wombat%fecol(i,j,k) = rdtts * wombat%fecol(i,j,k) * grid_tmask(i,j,k)
      wombat%ligK(i,j,k) = rdtts * wombat%ligK(i,j,k) * grid_tmask(i,j,k)
      wombat%feIII(i,j,k) = rdtts * wombat%feIII(i,j,k) * grid_tmask(i,j,k)
      wombat%felig(i,j,k) = rdtts * wombat%felig(i,j,k) * grid_tmask(i,j,k)
      wombat%fescasafe(i,j,k) = rdtts * wombat%fescasafe(i,j,k) * grid_tmask(i,j,k)
      wombat%fescalafe(i,j,k) = rdtts * wombat%fescalafe(i,j,k) * grid_tmask(i,j,k)
      wombat%safediss(i,j,k) = rdtts * wombat%safediss(i,j,k) * grid_tmask(i,j,k)
      wombat%lafediss(i,j,k) = rdtts * wombat%lafediss(i,j,k) * grid_tmask(i,j,k)
      wombat%disssi(i,j,k) = rdtts * wombat%disssi(i,j,k) * grid_tmask(i,j,k)
      wombat%bsidiss(i,j,k) = rdtts * wombat%bsidiss(i,j,k) * grid_tmask(i,j,k)
      wombat%phymorl(i,j,k) = rdtts * wombat%phymorl(i,j,k) * grid_tmask(i,j,k)
      wombat%diamorl(i,j,k) = rdtts * wombat%diamorl(i,j,k) * grid_tmask(i,j,k)
      wombat%zoomorl(i,j,k) = rdtts * wombat%zoomorl(i,j,k) * grid_tmask(i,j,k)
      wombat%mesmorl(i,j,k) = rdtts * wombat%mesmorl(i,j,k) * grid_tmask(i,j,k)
      wombat%zooprefphy(i,j,k) = rdtts * wombat%zooprefphy(i,j,k) * grid_tmask(i,j,k)
      wombat%zooprefdia(i,j,k) = rdtts * wombat%zooprefdia(i,j,k) * grid_tmask(i,j,k)
      wombat%zooprefsdet(i,j,k) = rdtts * wombat%zooprefsdet(i,j,k) * grid_tmask(i,j,k)
      wombat%zooeps(i,j,k) = rdtts * wombat%zooeps(i,j,k) * grid_tmask(i,j,k)
      wombat%zoograzphy(i,j,k) = rdtts * wombat%zoograzphy(i,j,k) * grid_tmask(i,j,k)
      wombat%zoograzdia(i,j,k) = rdtts * wombat%zoograzdia(i,j,k) * grid_tmask(i,j,k)
      wombat%zoograzsdet(i,j,k) = rdtts * wombat%zoograzsdet(i,j,k) * grid_tmask(i,j,k)
      wombat%zooegesphy(i,j,k) = rdtts * wombat%zooegesphy(i,j,k) * grid_tmask(i,j,k)
      wombat%zooegesdia(i,j,k) = rdtts * wombat%zooegesdia(i,j,k) * grid_tmask(i,j,k)
      wombat%zooegessdet(i,j,k) = rdtts * wombat%zooegessdet(i,j,k) * grid_tmask(i,j,k)
      wombat%zooassiphy(i,j,k) = rdtts * wombat%zooassiphy(i,j,k) * grid_tmask(i,j,k)
      wombat%zooassidia(i,j,k) = rdtts * wombat%zooassidia(i,j,k) * grid_tmask(i,j,k)
      wombat%zooassisdet(i,j,k) = rdtts * wombat%zooassisdet(i,j,k) * grid_tmask(i,j,k)
      wombat%zooexcrphy(i,j,k) = rdtts * wombat%zooexcrphy(i,j,k) * grid_tmask(i,j,k)
      wombat%zooexcrdia(i,j,k) = rdtts * wombat%zooexcrdia(i,j,k) * grid_tmask(i,j,k)
      wombat%zooexcrsdet(i,j,k) = rdtts * wombat%zooexcrsdet(i,j,k) * grid_tmask(i,j,k)
      wombat%mesprefphy(i,j,k) = rdtts * wombat%mesprefphy(i,j,k) * grid_tmask(i,j,k)
      wombat%mesprefdia(i,j,k) = rdtts * wombat%mesprefdia(i,j,k) * grid_tmask(i,j,k)
      wombat%mesprefsdet(i,j,k) = rdtts * wombat%mesprefsdet(i,j,k) * grid_tmask(i,j,k)
      wombat%mesprefldet(i,j,k) = rdtts * wombat%mesprefldet(i,j,k) * grid_tmask(i,j,k)
      wombat%mesprefzoo(i,j,k) = rdtts * wombat%mesprefzoo(i,j,k) * grid_tmask(i,j,k)
      wombat%meseps(i,j,k) = rdtts * wombat%meseps(i,j,k) * grid_tmask(i,j,k)
      wombat%mesgrazphy(i,j,k) = rdtts * wombat%mesgrazphy(i,j,k) * grid_tmask(i,j,k)
      wombat%mesgrazdia(i,j,k) = rdtts * wombat%mesgrazdia(i,j,k) * grid_tmask(i,j,k)
      wombat%mesgrazsdet(i,j,k) = rdtts * wombat%mesgrazsdet(i,j,k) * grid_tmask(i,j,k)
      wombat%mesgrazldet(i,j,k) = rdtts * wombat%mesgrazldet(i,j,k) * grid_tmask(i,j,k)
      wombat%mesgrazzoo(i,j,k) = rdtts * wombat%mesgrazzoo(i,j,k) * grid_tmask(i,j,k)
      wombat%mesegesphy(i,j,k) = rdtts * wombat%mesegesphy(i,j,k) * grid_tmask(i,j,k)
      wombat%mesegesdia(i,j,k) = rdtts * wombat%mesegesdia(i,j,k) * grid_tmask(i,j,k)
      wombat%mesegessdet(i,j,k) = rdtts * wombat%mesegessdet(i,j,k) * grid_tmask(i,j,k)
      wombat%mesegesldet(i,j,k) = rdtts * wombat%mesegesldet(i,j,k) * grid_tmask(i,j,k)
      wombat%mesegeszoo(i,j,k) = rdtts * wombat%mesegeszoo(i,j,k) * grid_tmask(i,j,k)
      wombat%mesassiphy(i,j,k) = rdtts * wombat%mesassiphy(i,j,k) * grid_tmask(i,j,k)
      wombat%mesassidia(i,j,k) = rdtts * wombat%mesassidia(i,j,k) * grid_tmask(i,j,k)
      wombat%mesassisdet(i,j,k) = rdtts * wombat%mesassisdet(i,j,k) * grid_tmask(i,j,k)
      wombat%mesassildet(i,j,k) = rdtts * wombat%mesassildet(i,j,k) * grid_tmask(i,j,k)
      wombat%mesassizoo(i,j,k) = rdtts * wombat%mesassizoo(i,j,k) * grid_tmask(i,j,k)
      wombat%mesexcrphy(i,j,k) = rdtts * wombat%mesexcrphy(i,j,k) * grid_tmask(i,j,k)
      wombat%mesexcrdia(i,j,k) = rdtts * wombat%mesexcrdia(i,j,k) * grid_tmask(i,j,k)
      wombat%mesexcrsdet(i,j,k) = rdtts * wombat%mesexcrsdet(i,j,k) * grid_tmask(i,j,k)
      wombat%mesexcrldet(i,j,k) = rdtts * wombat%mesexcrldet(i,j,k) * grid_tmask(i,j,k)
      wombat%mesexcrzoo(i,j,k) = rdtts * wombat%mesexcrzoo(i,j,k) * grid_tmask(i,j,k)
      wombat%tri_mumax(i,j,k) = rdtts * wombat%tri_mumax(i,j,k) * grid_tmask(i,j,k)
      wombat%tri_lfer(i,j,k) = rdtts * wombat%tri_lfer(i,j,k) * grid_tmask(i,j,k)
      wombat%tri_lpar(i,j,k) = rdtts * wombat%tri_lpar(i,j,k) * grid_tmask(i,j,k)
      wombat%nitrfix(i,j,k) = rdtts * wombat%nitrfix(i,j,k) * grid_tmask(i,j,k)
      wombat%pic2poc(i,j,k) = rdtts * wombat%pic2poc(i,j,k) * grid_tmask(i,j,k)
      wombat%dissratcal(i,j,k) = rdtts * wombat%dissratcal(i,j,k) * grid_tmask(i,j,k)
      wombat%dissratara(i,j,k) = rdtts * wombat%dissratara(i,j,k) * grid_tmask(i,j,k)
      wombat%dissratpoc(i,j,k) = rdtts * wombat%dissratpoc(i,j,k) * grid_tmask(i,j,k)
      wombat%aoa_loxy(i,j,k) = rdtts * wombat%aoa_loxy(i,j,k) * grid_tmask(i,j,k)
      wombat%aoa_lnh4(i,j,k) = rdtts * wombat%aoa_lnh4(i,j,k) * grid_tmask(i,j,k)
      wombat%aoa_mu(i,j,k) = rdtts * wombat%aoa_mu(i,j,k) * grid_tmask(i,j,k)
      wombat%aox_lnh4(i,j,k) = rdtts * wombat%aox_lnh4(i,j,k) * grid_tmask(i,j,k)
      wombat%aox_mu(i,j,k) = rdtts * wombat%aox_mu(i,j,k) * grid_tmask(i,j,k)
      wombat%ammox(i,j,k) = rdtts * wombat%ammox(i,j,k) * grid_tmask(i,j,k)
      wombat%anammox(i,j,k) = rdtts * wombat%anammox(i,j,k) * grid_tmask(i,j,k)
      wombat%phymorq(i,j,k) = rdtts * wombat%phymorq(i,j,k) * grid_tmask(i,j,k)
      wombat%diamorq(i,j,k) = rdtts * wombat%diamorq(i,j,k) * grid_tmask(i,j,k)
      wombat%zoomorq(i,j,k) = rdtts * wombat%zoomorq(i,j,k) * grid_tmask(i,j,k)
      wombat%mesmorq(i,j,k) = rdtts * wombat%mesmorq(i,j,k) * grid_tmask(i,j,k)
      wombat%sdetremi(i,j,k) = rdtts * wombat%sdetremi(i,j,k) * grid_tmask(i,j,k)
      wombat%sdetferemi(i,j,k) = rdtts * wombat%sdetferemi(i,j,k) * grid_tmask(i,j,k)
      wombat%ldetremi(i,j,k) = rdtts * wombat%ldetremi(i,j,k) * grid_tmask(i,j,k)
      wombat%ldetferemi(i,j,k) = rdtts * wombat%ldetferemi(i,j,k) * grid_tmask(i,j,k)
      wombat%docremi(i,j,k) = rdtts * wombat%docremi(i,j,k) * grid_tmask(i,j,k)
      wombat%zoodiss(i,j,k) = rdtts * wombat%zoodiss(i,j,k) * grid_tmask(i,j,k)
      wombat%mesdiss(i,j,k) = rdtts * wombat%mesdiss(i,j,k) * grid_tmask(i,j,k)
      wombat%caldiss(i,j,k) = rdtts * wombat%caldiss(i,j,k) * grid_tmask(i,j,k)
      wombat%aradiss(i,j,k) = rdtts * wombat%aradiss(i,j,k) * grid_tmask(i,j,k)
      wombat%pocdiss(i,j,k) = rdtts * wombat%pocdiss(i,j,k) * grid_tmask(i,j,k)
      wombat%fecoag2safe(i,j,k) = rdtts * wombat%fecoag2safe(i,j,k) * grid_tmask(i,j,k)
      wombat%fecoag2lafe(i,j,k) = rdtts * wombat%fecoag2lafe(i,j,k) * grid_tmask(i,j,k)
      wombat%phy_dfeupt(i,j,k) = rdtts * wombat%phy_dfeupt(i,j,k) * grid_tmask(i,j,k)
      wombat%dia_dfeupt(i,j,k) = rdtts * wombat%dia_dfeupt(i,j,k) * grid_tmask(i,j,k)

    enddo; enddo; enddo


    !-----------------------------------------------------------------------!
    !-----------------------------------------------------------------------!
    !-----------------------------------------------------------------------!
    !  [Step 19] Additional operations on tracers                           !
    !-----------------------------------------------------------------------!
    !-----------------------------------------------------------------------!
    !-----------------------------------------------------------------------!

    ! Note: shallow (<=200m) columns no longer get a bottom-cell dFe overwrite here. Instead
    ! detfesedfloor is applied to the sediment reservoir (see Step 21).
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
    !  [Step 20] Compute sinking rates of detrital pools                    !
    !-----------------------------------------------------------------------!
    !-----------------------------------------------------------------------!
    !-----------------------------------------------------------------------!

    call g_tracer_get_pointer(tracer_list, 'sdet', 'vmove', wombat%p_wsdet) ! [m/s]
    call g_tracer_get_pointer(tracer_list, 'sdetfe', 'vmove', wombat%p_wsdetfe) ! [m/s]
    call g_tracer_get_pointer(tracer_list, 'ldet', 'vmove', wombat%p_wldet) ! [m/s]
    call g_tracer_get_pointer(tracer_list, 'ldetfe', 'vmove', wombat%p_wldetfe) ! [m/s]
    call g_tracer_get_pointer(tracer_list, 'ldetsi', 'vmove', wombat%p_wldetsi) ! [m/s]
    call g_tracer_get_pointer(tracer_list, 'caco3', 'vmove', wombat%p_wcaco3) ! [m/s]
    call g_tracer_get_pointer(tracer_list, 'safe', 'vmove', wombat%p_wsafe) ! [m/s]
    call g_tracer_get_pointer(tracer_list, 'lafe', 'vmove', wombat%p_wlafe) ! [m/s]

    ! Variable sinking rates of organic detritus (positive for sinking when GOLDtridiag == .true.)
    !                                            (negative for sinking when IOWtridiag ==.true.)
    ! Note: sinking distances are limited in the vertdiff solver to prevent characteristics crossing within a timestep

    do j = jsc,jec; do i = isc,iec
      if (grid_kmt(i,j)>0) then

        ! 1. Find the average radius of particles in the community
        !    For phytoplankton, we use Wickman et al. (2024):
        !    - Volume = Biomass ** 0.65
        !    - Diameter = ( (6/pi) * Volume ) ** (1/3)
        !    - therefore, diameter = ( (6/pi) * Biomass ** 0.65 ) ** (1/3)
        phy_mmolm3 = max(epsi, wombat%p_phy(i,j,1,tau) ) / mmol_m3_to_mol_kg  ![mmol/m3]
        dia_mmolm3 = max(epsi, wombat%p_dia(i,j,1,tau) ) / mmol_m3_to_mol_kg  ![mmol/m3]
        zoo_mmolm3 = max(epsi, wombat%p_zoo(i,j,1,tau) ) / mmol_m3_to_mol_kg  ![mmol/m3]
        mes_mmolm3 = max(epsi, wombat%p_mes(i,j,1,tau) ) / mmol_m3_to_mol_kg  ![mmol/m3]
        !rad_phy = wombat%phyrad0 * 0.5 * (6.0/pi * phy_mmolm3**0.65)**0.33 * 1e-6 ! [m]
        !rad_dia = wombat%diarad0 * 0.5 * (6.0/pi * dia_mmolm3**0.65)**0.33 * 1e-6 ! [m]
        ! ... simplifies to:
        rad_phy = wombat%phyrad0 * phy_mmolm3**0.217 * 0.62e-6 ! [m]
        rad_dia = wombat%diarad0 * dia_mmolm3**0.217 * 0.62e-6 ! [m]
        !    For microzoo (protists) we use Menden-Deuer & Lessard (2000) exponent
        !      of 0.939 that relates carbon biomass to volume
        !rad_zoo = wombat%zoorad0 * 0.5 * (6.0/pi * zoo_mmolm3**1.065)**0.33 * 1e-6 ! [m]
        ! simplifies to:
        rad_zoo = wombat%zoorad0 * zoo_mmolm3**0.355 * 0.62e-6 ! [m]
        !    For mesozoo we use the length-weight relationships for copepods from
        !      Uye (1982) and Lehette & Hernandez-Leon (2009)) of 1/3
        !rad_mes = wombat%mesrad0 * 0.5 * mes_mmolm3**0.33 * 1e-6 ! [m]
        rad_mes = wombat%mesrad0 * mes_mmolm3**0.33 * 0.5e-6 ! [m]
        if (phy_mmolm3 + zoo_mmolm3 > epsi) then
          rad_sdet = min(1e-3, max(1e-6, (rad_phy*phy_mmolm3 + rad_zoo*zoo_mmolm3) / (phy_mmolm3 + zoo_mmolm3)))
        else
          rad_sdet = min(1e-3, max(1e-6, 0.5 * (rad_phy + rad_zoo)))
        endif
        if (dia_mmolm3 + mes_mmolm3 > epsi) then
          rad_ldet = min(1e-3, max(1e-6, (rad_dia*dia_mmolm3 + rad_mes*mes_mmolm3) / (dia_mmolm3 + mes_mmolm3)))
        else
          rad_ldet = min(1e-3, max(1e-6, 0.5 * (rad_dia + rad_mes)))
        endif

        ! Run through the water column and compute the sinking rates via Rubey's equation:
        !  - radius,
        !  - density and
        !  - dynamic viscosity of seawater (that depends on T, S, and P)
        wsink1(:) = 0.0
        wsink2(:) = 0.0
        do k = 1,grid_kmt(i,j)

          if (do_viscous_sinking) then
            temp2 = Temp(i,j,k) * Temp(i,j,k)
            temp3 = temp2 * Temp(i,j,k)
            temp4 = temp3 * Temp(i,j,k)
            temp5 = temp4 * Temp(i,j,k)
            ! 2. Compute seawater dynamic viscosity
            !  2a. Compute seawater dynamic viscosity at atmospheric pressure
            !    - Equations 22 and 23 from Sharqawy et al., 2010, https://doi.org/10.5004/dwt.2010.1079
            !      based off Isdale et al. (1972) "Physical properties of sea water solutions: viscosity, Desalination"
            !      that relate temperature (0 - 180 degC) and salinity (0 - 150 psu) to dynamic viscosity (kg/m/s)
            at = 1.541 + 1.998e-2*Temp(i,j,k) - 9.52e-5*temp2
            bt = 7.974 - 7.561e-2*Temp(i,j,k) + 4.724e-4*temp2
            mu_w = 4.2844e-5 + 1.0/(0.157 * (Temp(i,j,k) + 64.993)**2 - 91.296)
            wombat%dynvis_sw(i,j,k) = mu_w * (1 + at*Salt(i,j,k)*1e-3 + bt*(Salt(i,j,k)*1e-3)**2)
            !  2b. Find the effect of T and density changes on pure water using the IAPWS formulation
            ! ---- rho_w(z) : density estimate for pure water with pressure changes
            !        - rho0(T) comes from UNESCO/EOS-80 Eq. 14
            !        - rho_w(T,z) is the linearized form of the first-order compressibility correction
            ! ---- mu0(T^) : dilute-gas term (Eq. 11 in IAPWS 2008)
            ! ---- mu1(T^,rho^) : contribution to viscosity by finite density (Eq. 12 in IAPWS 2008)
            P_MPa  = (101325.0 + 9.81 * 1025.0 * wombat%zm(i,j,k)) * 1e-6  ! [MPa]
            rho0 = 999.842594 + 6.793952e-2*Temp(i,j,k) - 9.095290e-3*temp2 &
                   + 1.001685e-4*temp3 - 1.120083e-6*temp4 + 6.536332e-9*temp5  ! kg/m^3
            rho_w = rho0 / (1.0 - (P_MPa - 0.101325) / 2.2e3)
            T_hat   = (Temp(i,j,k)+273.15) / T_star
            rho_hat = rho_w / rho_star
            invT_hat = 1.0 / T_hat
            invT_hat2 = invT_hat * invT_hat
            invT_hat3 = invT_hat2 * invT_hat
            ! Find the dynamic viscosity at the dilute gas-limit (mu0)
            mu0 = 100*sqrt(T_hat) / ( mu0_H(1) + mu0_H(2)*invT_hat + mu0_H(3)*invT_hat2 + mu0_H(4)*invT_hat3 )
            ! Find the dynamic viscosity at the dilute gas-limit (mu1)
            at = 1.0 / T_hat - 1.0
            bt = rho_hat - 1.0
            poly = 0.0
            do iter = 1,21
              zval = mu1_H(iter) * at**mu1_i(iter) * bt**mu1_j(iter)
              poly = poly + zval
            enddo
            mu1 = exp(rho_hat * poly)
            mu_w_iapws = (mu0 * mu1) * mu_star  ! [Pa·s = kg/m/s]
            !  2c. Salinity corrected viscosity * pressure factor (i.e., mu_w_iapws / mu_w)
            !      NOTE: the dynamic viscosity of water actually decreases with pressure at
            !            low temperatures (Percy W. Bridgman 1925 "The Viscosity of Liquids under Pressure")
            wombat%dynvis_sw(i,j,k) = wombat%dynvis_sw(i,j,k) * mu_w_iapws / mu_w
          endif

          ! 3. Apply mineral ballasting to size classes (CaCO3 --> small, BSi --> large) and determine mass
          sdet_mmolm3 = max(epsi, wombat%p_sdet(i,j,k,tau) ) / mmol_m3_to_mol_kg  ![mmol/m3]
          ldet_mmolm3 = max(epsi, wombat%p_ldet(i,j,k,tau) ) / mmol_m3_to_mol_kg  ![mmol/m3]
          caco3_mmolm3 = max(epsi, wombat%p_caco3(i,j,k,tau) ) / mmol_m3_to_mol_kg  ![mmol/m3]
          ldetsi_mmolm3 = max(epsi, wombat%p_ldetsi(i,j,k,tau) ) / mmol_m3_to_mol_kg  ![mmol/m3]
          mass_sdet = sdet_mmolm3 * 1e-3 * 12.0 * 1e-3 * 2.5    ! [kg/m3] (assuming C is 40% of total mass)
          mass_ldet = ldet_mmolm3 * 1e-3 * 12.0 * 1e-3 * 2.5  ! [kg/m3] (assuming C is 40% of total mass)
          mass_caco3 = caco3_mmolm3 * 1e-3 * 100.0 * 1e-3     ! [kg/m3] (assuming CaCO3 is 100% of total mass)
          mass_bsi = ldetsi_mmolm3 * 1e-3 * 60.0 * 1e-3       ! [kg/m3] (assuming SiO2 is 100% of total mass)
          mass_small = mass_sdet + mass_caco3
          mass_large = mass_ldet + mass_bsi
          if (mass_small > epsi) then
            w1 = mass_sdet / mass_small
            w2 = mass_caco3 / mass_small
            rho_small = 1.0 / (max( w1/wombat%detrho + w2/wombat%caco3rho, epsi)) ! [kg/m3]
          else
            rho_small = wombat%detrho
          endif
          if (mass_large > epsi) then
            w1 = mass_ldet / mass_large
            w2 = mass_bsi / mass_large
            rho_large = 1.0 / (max( w1/wombat%detrho + w2/wombat%bsirho, epsi)) ! [kg/m3]
          else
            rho_large = wombat%detrho
          endif

          ! 4. Compute excess density given the mass of particles and their porosity
          wombat%sdet_density(i,j,k) = (1.0 - wombat%sdetphi) * rho_small + wombat%sdetphi * 1025.0 ! [kg/m3]
          wombat%ldet_density(i,j,k) = (1.0 - wombat%ldetphi) * rho_large + wombat%ldetphi * 1025.0 ! [kg/m3]

          ! 4. Compute the Rubey equation for sinking rates of particles (see Rubey, 1933)
          wsink1(k) = ( sqrt( 4.0/3.0 * 9.8 * 1025.0 * (wombat%sdet_density(i,j,k) - 1025.0) &
                        * rad_sdet**3.0 + 9.0*wombat%dynvis_sw(i,j,k)**2.0 ) &
                        - 3.0*wombat%dynvis_sw(i,j,k) ) / (1025.0 * rad_sdet) ! [m/s]
          wsink2(k) = ( sqrt( 4.0/3.0 * 9.8 * 1025.0 * (wombat%ldet_density(i,j,k) - 1025.0) &
                        * rad_ldet**3.0 + 9.0*wombat%dynvis_sw(i,j,k)**2.0 ) &
                        - 3.0*wombat%dynvis_sw(i,j,k) ) / (1025.0 * rad_ldet) ! [m/s]

        enddo
        wombat%p_wsdet(i,j,:) = wsink1(:)
        wombat%p_wsdetfe(i,j,:) = wsink1(:)
        wombat%p_wldet(i,j,:) = wsink2(:)
        wombat%p_wldetfe(i,j,:) = wsink2(:)
        wombat%p_wldetsi(i,j,:) = wsink2(:)
        wombat%p_wcaco3(i,j,:) = wsink1(:)
        wombat%p_wsafe(i,j,:) = wombat%wsafe
        wombat%p_wlafe(i,j,:) = wombat%wlafe
        wombat%sdet_radius(i,j) = rad_sdet
        wombat%ldet_radius(i,j) = rad_ldet
      else
        wombat%p_wsdet(i,j,:) = 0.0
        wombat%p_wsdetfe(i,j,:) = 0.0
        wombat%p_wldet(i,j,:) = 0.0
        wombat%p_wldetfe(i,j,:) = 0.0
        wombat%p_wldetsi(i,j,:) = 0.0
        wombat%p_wcaco3(i,j,:) = 0.0
        wombat%p_wsafe(i,j,:) = 0.0
        wombat%p_wlafe(i,j,:) = 0.0
      endif
    enddo; enddo


    !-----------------------------------------------------------------------!
    !-----------------------------------------------------------------------!
    !-----------------------------------------------------------------------!
    !  [Step 21] Sedimentary processes                                      !
    !-----------------------------------------------------------------------!
    !-----------------------------------------------------------------------!
    !-----------------------------------------------------------------------!
    !-----------------------------------------------------------------------

    call g_tracer_get_pointer(tracer_list, 'det_sediment', 'field', wombat%p_det_sediment) ! [mol/m2]
    call g_tracer_get_pointer(tracer_list, 'detfe_sediment', 'field', wombat%p_detfe_sediment) ! [mol/m2]
    call g_tracer_get_pointer(tracer_list, 'detsi_sediment', 'field', wombat%p_detsi_sediment) ! [mol/m2]
    call g_tracer_get_pointer(tracer_list, 'caco3_sediment', 'field', wombat%p_caco3_sediment) ! [mol/m2]

    ! Ensure adequate detrital Fe supply in shallow waters. This replaces the previous approach
    ! (taken from WOMBAT legace) of setting the bottom cell dFe concentration to 1 nM.
    do j = jsc,jec; do i = isc,iec;
      if (grid_kmt(i,j) > 0) then
        k = grid_kmt(i,j)
        if (wombat%zw(i,j,k) <= 200) then
          wombat%p_detfe_sediment(i,j,1) = max(wombat%detfesedfloor * 1.0e-6, wombat%p_detfe_sediment(i,j,1))
        endif
      endif
    enddo; enddo

    ! Get bottom conditions, including those that influence bottom fluxes. Bottom conditions are
    ! calculated over a layer defined by wombat%bottom_thickness (default 0.1 m). This is done because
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
            wombat%sednh4(i,j) = wombat%sednh4(i,j) + wombat%p_nh4(i,j,k,tau) * dzt(i,j,k) ! [m*mol/kg]
            wombat%sedsil(i,j) = wombat%sedsil(i,j) + wombat%p_sil(i,j,k,tau) * dzt(i,j,k) ! [m*mol/kg]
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
        wombat%sednh4(i,j) = wombat%sednh4(i,j) - wombat%p_nh4(i,j,k_bot,tau) * dzt_bot_os ! [m*mol/kg]
        wombat%sedsil(i,j) = wombat%sedsil(i,j) - wombat%p_sil(i,j,k_bot,tau) * dzt_bot_os ! [m*mol/kg]
        wombat%sedo2(i,j) = wombat%sedo2(i,j) - wombat%p_o2(i,j,k_bot,tau) * dzt_bot_os ! [m*mol/kg]
        wombat%seddic(i,j) = wombat%seddic(i,j) - wombat%p_dic(i,j,k_bot,tau) * dzt_bot_os ! [m*mol/kg]
        wombat%sedalk(i,j) = wombat%sedalk(i,j) - wombat%p_alk(i,j,k_bot,tau) * dzt_bot_os ! [m*mol/kg]
        wombat%sedhtotal(i,j) = wombat%sedhtotal(i,j) - wombat%htotal(i,j,k_bot) * dzt_bot_os ! [m*mol/kg]
        ! Convert to mol/kg
        wombat%sedtemp(i,j) = wombat%sedtemp(i,j) / wombat%bottom_thickness ! [degC]
        wombat%sedsalt(i,j) = wombat%sedsalt(i,j) / wombat%bottom_thickness ! [psu]
        wombat%sedno3(i,j) = wombat%sedno3(i,j) / wombat%bottom_thickness ! [mol/kg]
        wombat%sednh4(i,j) = wombat%sednh4(i,j) / wombat%bottom_thickness ! [mol/kg]
        wombat%sedsil(i,j) = wombat%sedsil(i,j) / wombat%bottom_thickness ! [mol/kg]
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
        ! relevant over 10 cm, and therefore can be converted to mol/m3 via division by 0.1 and then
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
        max(0.0, wombat%sedsil(:,:)), &
        max(0.0, wombat%sedalk(:,:)), &
        wombat%sedhtotal(:,:)*wombat%htotal_scale_lo, &
        wombat%sedhtotal(:,:)*wombat%htotal_scale_hi, &
        wombat%sedhtotal(:,:), &
        co2_calc=trim(co2_calc), zt=wombat%seddep(:,:), &
        co3_ion=wombat%sedco3(:,:), &
        omega_calc=wombat%sedomega_cal(:,:))

    do j = jsc,jec; do i = isc,iec;
      k = grid_kmt(i,j)
      if (k > 0) then
        fbc = wombat%bbioh ** (wombat%sedtemp(i,j))

        !!!~~~ Determine the maximum potential sedimentary remineralisation rate ~~~!!!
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

        !!!~~~ Hydrolysis ~~~!!!
        o2lim = 1.0 - exp(-max(0.0, wombat%sedo2(i,j))/mmol_m3_to_mol_kg)
        wombat%det_sed_hydrol(i,j) = wombat%det_sed_remin(i,j) * (1.0 - wombat%fdenit(i,j)) * o2lim

        !!!~~~ Real hydrolysis/remineralisation rate and fdenit in sediments ~~~!!!
        wombat%det_sed_remin(i,j) = wombat%det_sed_denit(i,j) + wombat%det_sed_hydrol(i,j)
        wombat%fdenit(i,j) = wombat%det_sed_denit(i,j) / (wombat%det_sed_remin(i,j) + epsi)

        !!!~~~ Biogenic silica ~~~!!!
        zval = max(273.15, wombat%sedtemp(i,j) + 273.15)  ! temperature in Kelvin
        sdet_mmolm3 = max(epsi, wombat%p_sdet(i,j,k,tau) ) / mmol_m3_to_mol_kg  ![mmol/m3] ! pjb - ideally this would be particle associated
        ldet_mmolm3 = max(epsi, wombat%p_ldet(i,j,k,tau) ) / mmol_m3_to_mol_kg  ![mmol/m3] ! pjb - ideally this would be particle associated
        disssi_temp = exp(wombat%bsi_alpha + 0.0833*wombat%sedtemp(i,j)) / 3600.0 ! [1/s]
        disssi_usat = 1 - min(1.0, wombat%p_sil(i,j,k,tau) / max(wombat%sileqc(i,j,k), 1e-3))
        disssi_bact = 1.0 + wombat%bsi_fbac * ((sdet_mmolm3 + ldet_mmolm3) / ( sdet_mmolm3 + ldet_mmolm3 + wombat%bsi_kbac ))
        wombat%detsi_sed_remin(i,j) = wombat%p_detsi_sediment(i,j,1) * disssi_temp * disssi_usat * disssi_bact! [mol/m2/s]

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
        wombat%b_doc(i,j) = -wombat%det_sed_hydrol(i,j) ! [mol/m2/s]
        wombat%b_nh4(i,j) = -wombat%det_sed_remin(i,j) * 16/122.0 ! [mol/m2/s]
        wombat%b_no3(i,j) = wombat%det_sed_denit(i,j) * 105.6/122.0 ! [molN/m2/s]
        wombat%b_o2(i,j) = 0.0 ! [mol/m2/s]
        wombat%b_dic(i,j) = -wombat%caco3_sed_remin(i,j) - wombat%det_sed_denit(i,j) ! [mol/m2/s]
        if (do_tracer_dicr) wombat%b_dicr(i,j) = wombat%b_dic(i,j) ! [mol/m2/s]
        wombat%b_fe(i,j) = -1.0 * wombat%detfe_sed_remin(i,j) ! [mol/m2/s]
        wombat%b_sil(i,j) = -1.0 * wombat%detsi_sed_remin(i,j) ! [mol/m2/s]
        wombat%b_alk(i,j) = -2.0 * wombat%caco3_sed_remin(i,j) - wombat%b_no3(i,j) + wombat%b_nh4(i,j) ! [mol/m2/s]
      endif
    enddo; enddo


    ! Apply remineralisation rates to sediment tracers
    !-----------------------------------------------------------------------
    do j = jsc,jec; do i = isc,iec;

      if (grid_kmt(i,j) > 0) then
        wombat%p_det_sediment(i,j,1) = wombat%p_det_sediment(i,j,1) - dt * wombat%det_sed_remin(i,j) ! [mol/m2]
        wombat%p_detfe_sediment(i,j,1) = wombat%p_detfe_sediment(i,j,1) - dt * wombat%detfe_sed_remin(i,j) ! [mol/m2]
        wombat%p_detsi_sediment(i,j,1) = wombat%p_detsi_sediment(i,j,1) - dt * wombat%detsi_sed_remin(i,j) ! [mol/m2]
        wombat%p_caco3_sediment(i,j,1) = wombat%p_caco3_sediment(i,j,1) - dt * wombat%caco3_sed_remin(i,j) ! [mol/m2]
      endif
    enddo; enddo

    call g_tracer_set_values(tracer_list, 'doc', 'btf', wombat%b_doc, isd, jsd)
    call g_tracer_set_values(tracer_list, 'no3', 'btf', wombat%b_no3, isd, jsd)
    call g_tracer_set_values(tracer_list, 'nh4', 'btf', wombat%b_nh4, isd, jsd)
    call g_tracer_set_values(tracer_list, 'o2', 'btf', wombat%b_o2, isd, jsd)
    call g_tracer_set_values(tracer_list, 'dic', 'btf', wombat%b_dic, isd, jsd)
    if (do_tracer_dicr) call g_tracer_set_values(tracer_list, 'dicr', 'btf', wombat%b_dicr, isd, jsd)
    call g_tracer_set_values(tracer_list, 'fe', 'btf', wombat%b_fe, isd, jsd)
    call g_tracer_set_values(tracer_list, 'sil', 'btf', wombat%b_sil, isd, jsd)
    call g_tracer_set_values(tracer_list, 'alk', 'btf', wombat%b_alk, isd, jsd)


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

    if (wombat%id_nh4_vstf > 0) &
      used = g_send_data(wombat%id_nh4_vstf, wombat%nh4_vstf, model_time, &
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

    if (wombat%id_npp3d > 0) &
      used = g_send_data(wombat%id_npp3d, wombat%npp3d, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_rpp3d > 0) &
      used = g_send_data(wombat%id_rpp3d, wombat%rpp3d, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_zsp3d > 0) &
      used = g_send_data(wombat%id_zsp3d, wombat%zsp3d, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_npp2d > 0) then
      wombat%npp2d = 0.0
      do k = 1,nk
        wombat%npp2d(isc:iec,jsc:jec) = wombat%npp2d(isc:iec,jsc:jec) + &
            wombat%npp3d(isc:iec,jsc:jec,k) * rho_dzt(isc:iec,jsc:jec,k) ! [mol/m2/s]
      enddo
      used = g_send_data(wombat%id_npp2d, wombat%npp2d, model_time, &
          rmask=grid_tmask(:,:,1), is_in=isc, js_in=jsc, ie_in=iec, je_in=jec)
    endif

    if (wombat%id_rpp2d > 0) then
      wombat%rpp2d = 0.0
      do k = 1,nk
        wombat%rpp2d(isc:iec,jsc:jec) = wombat%rpp2d(isc:iec,jsc:jec) + &
            wombat%rpp3d(isc:iec,jsc:jec,k) * rho_dzt(isc:iec,jsc:jec,k) ! [mol/m2/s]
      enddo
      used = g_send_data(wombat%id_rpp2d, wombat%rpp2d, model_time, &
          rmask=grid_tmask(:,:,1), is_in=isc, js_in=jsc, ie_in=iec, je_in=jec)
    endif

    if (wombat%id_zsp2d > 0) then
      wombat%zsp2d = 0.0
      do k = 1,nk
        wombat%zsp2d(isc:iec,jsc:jec) = wombat%zsp2d(isc:iec,jsc:jec) + &
            wombat%zsp3d(isc:iec,jsc:jec,k) * rho_dzt(isc:iec,jsc:jec,k) ! [mol/m2/s]
      enddo
      used = g_send_data(wombat%id_zsp2d, wombat%zsp2d, model_time, &
          rmask=grid_tmask(:,:,1), is_in=isc, js_in=jsc, ie_in=iec, je_in=jec)
    endif

    if (wombat%id_dynvis_sw > 0) &
      used = g_send_data(wombat%id_dynvis_sw, wombat%dynvis_sw, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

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

    if (wombat%id_phy_lnh4 > 0) &
      used = g_send_data(wombat%id_phy_lnh4, wombat%phy_lnh4, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_phy_lno3 > 0) &
      used = g_send_data(wombat%id_phy_lno3, wombat%phy_lno3, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_phy_lfer > 0) &
      used = g_send_data(wombat%id_phy_lfer, wombat%phy_lfer, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_phy_dfeupt > 0) &
      used = g_send_data(wombat%id_phy_dfeupt, wombat%phy_dfeupt, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_dia_mumax > 0) &
      used = g_send_data(wombat%id_dia_mumax, wombat%dia_mumax, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_dia_mu > 0) &
      used = g_send_data(wombat%id_dia_mu, wombat%dia_mu, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_dchl_mu > 0) &
      used = g_send_data(wombat%id_dchl_mu, wombat%dchl_mu, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_dia_kni > 0) &
      used = g_send_data(wombat%id_dia_kni, wombat%dia_kni, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_dia_kfe > 0) &
      used = g_send_data(wombat%id_dia_kfe, wombat%dia_kfe, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_dia_ksi > 0) &
      used = g_send_data(wombat%id_dia_ksi, wombat%dia_ksi, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_dia_lpar > 0) &
      used = g_send_data(wombat%id_dia_lpar, wombat%dia_lpar, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_dia_lnit > 0) &
      used = g_send_data(wombat%id_dia_lnit, wombat%dia_lnit, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_dia_lnh4 > 0) &
      used = g_send_data(wombat%id_dia_lnh4, wombat%dia_lnh4, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_dia_lno3 > 0) &
      used = g_send_data(wombat%id_dia_lno3, wombat%dia_lno3, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_dia_lfer > 0) &
      used = g_send_data(wombat%id_dia_lfer, wombat%dia_lfer, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_dia_lsil > 0) &
      used = g_send_data(wombat%id_dia_lsil, wombat%dia_lsil, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_dia_dfeupt > 0) &
      used = g_send_data(wombat%id_dia_dfeupt, wombat%dia_dfeupt, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_dia_silupt > 0) &
      used = g_send_data(wombat%id_dia_silupt, wombat%dia_silupt, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_tri_lfer > 0) &
      used = g_send_data(wombat%id_tri_lfer, wombat%tri_lfer, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_tri_lpar > 0) &
      used = g_send_data(wombat%id_tri_lpar, wombat%tri_lpar, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_tri_mumax > 0) &
      used = g_send_data(wombat%id_tri_mumax, wombat%tri_mumax, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_feIII > 0) &
      used = g_send_data(wombat%id_feIII, wombat%feIII, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_sileqc > 0) &
      used = g_send_data(wombat%id_sileqc, wombat%sileqc, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_disssi > 0) &
      used = g_send_data(wombat%id_disssi, wombat%disssi, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_bsidiss > 0) &
      used = g_send_data(wombat%id_bsidiss, wombat%bsidiss, model_time, &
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

    if (wombat%id_fescasafe > 0) &
      used = g_send_data(wombat%id_fescasafe, wombat%fescasafe, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_fescalafe > 0) &
      used = g_send_data(wombat%id_fescalafe, wombat%fescalafe, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_fecoag2safe > 0) &
      used = g_send_data(wombat%id_fecoag2safe, wombat%fecoag2safe, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_fecoag2lafe > 0) &
      used = g_send_data(wombat%id_fecoag2lafe, wombat%fecoag2lafe, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_safediss > 0) &
      used = g_send_data(wombat%id_safediss, wombat%safediss, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_lafediss > 0) &
      used = g_send_data(wombat%id_lafediss, wombat%lafediss, model_time, &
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

    if (wombat%id_phydoc > 0) &
      used = g_send_data(wombat%id_phydoc, wombat%phydoc, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_phymorl > 0) &
      used = g_send_data(wombat%id_phymorl, wombat%phymorl, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_phymorq > 0) &
      used = g_send_data(wombat%id_phymorq, wombat%phymorq, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_dia_feupreg > 0) &
      used = g_send_data(wombat%id_dia_feupreg, wombat%dia_feupreg, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_dia_fedoreg > 0) &
      used = g_send_data(wombat%id_dia_fedoreg, wombat%dia_fedoreg, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_dia_sidoreg > 0) &
      used = g_send_data(wombat%id_dia_sidoreg, wombat%dia_sidoreg, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_diagrow > 0) &
      used = g_send_data(wombat%id_diagrow, wombat%diagrow, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_diadoc > 0) &
      used = g_send_data(wombat%id_diadoc, wombat%diadoc, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_diamorl > 0) &
      used = g_send_data(wombat%id_diamorl, wombat%diamorl, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_diamorq > 0) &
      used = g_send_data(wombat%id_diamorq, wombat%diamorq, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_zooeps > 0) &
      used = g_send_data(wombat%id_zooeps, wombat%zooeps, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_zooprefphy > 0) &
      used = g_send_data(wombat%id_zooprefphy, wombat%zooprefphy, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_zooprefdia > 0) &
      used = g_send_data(wombat%id_zooprefdia, wombat%zooprefdia, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_zooprefsdet > 0) &
      used = g_send_data(wombat%id_zooprefsdet, wombat%zooprefsdet, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_zoograzphy > 0) &
      used = g_send_data(wombat%id_zoograzphy, wombat%zoograzphy, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_zoograzdia > 0) &
      used = g_send_data(wombat%id_zoograzdia, wombat%zoograzdia, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_zoograzsdet > 0) &
      used = g_send_data(wombat%id_zoograzsdet, wombat%zoograzsdet, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_zoomorl > 0) &
      used = g_send_data(wombat%id_zoomorl, wombat%zoomorl, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_zoomorq > 0) &
      used = g_send_data(wombat%id_zoomorq, wombat%zoomorq, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_zooassiphy > 0) &
      used = g_send_data(wombat%id_zooassiphy, wombat%zooassiphy, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_zooassidia > 0) &
      used = g_send_data(wombat%id_zooassidia, wombat%zooassidia, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_zooassisdet > 0) &
      used = g_send_data(wombat%id_zooassisdet, wombat%zooassisdet, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_zooexcrphy > 0) &
      used = g_send_data(wombat%id_zooexcrphy, wombat%zooexcrphy, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_zooexcrdia > 0) &
      used = g_send_data(wombat%id_zooexcrdia, wombat%zooexcrdia, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_zooexcrsdet > 0) &
      used = g_send_data(wombat%id_zooexcrsdet, wombat%zooexcrsdet, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_zooegesphy > 0) &
      used = g_send_data(wombat%id_zooegesphy, wombat%zooegesphy, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_zooegesdia > 0) &
      used = g_send_data(wombat%id_zooegesdia, wombat%zooegesdia, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_zooegessdet > 0) &
      used = g_send_data(wombat%id_zooegessdet, wombat%zooegessdet, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_meseps > 0) &
      used = g_send_data(wombat%id_meseps, wombat%meseps, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_mesprefphy > 0) &
      used = g_send_data(wombat%id_mesprefphy, wombat%mesprefphy, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_mesprefdia > 0) &
      used = g_send_data(wombat%id_mesprefdia, wombat%mesprefdia, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_mesprefsdet > 0) &
      used = g_send_data(wombat%id_mesprefsdet, wombat%mesprefsdet, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_mesprefldet > 0) &
      used = g_send_data(wombat%id_mesprefldet, wombat%mesprefldet, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_mesprefzoo > 0) &
      used = g_send_data(wombat%id_mesprefzoo, wombat%mesprefzoo, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_mesgrazphy > 0) &
      used = g_send_data(wombat%id_mesgrazphy, wombat%mesgrazphy, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_mesgrazdia > 0) &
      used = g_send_data(wombat%id_mesgrazdia, wombat%mesgrazdia, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_mesgrazsdet > 0) &
      used = g_send_data(wombat%id_mesgrazsdet, wombat%mesgrazsdet, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_mesgrazldet > 0) &
      used = g_send_data(wombat%id_mesgrazldet, wombat%mesgrazldet, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_mesgrazzoo > 0) &
      used = g_send_data(wombat%id_mesgrazzoo, wombat%mesgrazzoo, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_mesmorl > 0) &
      used = g_send_data(wombat%id_mesmorl, wombat%mesmorl, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_mesmorq > 0) &
      used = g_send_data(wombat%id_mesmorq, wombat%mesmorq, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_mesassiphy > 0) &
      used = g_send_data(wombat%id_mesassiphy, wombat%mesassiphy, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_mesassidia > 0) &
      used = g_send_data(wombat%id_mesassidia, wombat%mesassidia, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_mesassisdet > 0) &
      used = g_send_data(wombat%id_mesassisdet, wombat%mesassisdet, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_mesassildet > 0) &
      used = g_send_data(wombat%id_mesassildet, wombat%mesassildet, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_mesassizoo > 0) &
      used = g_send_data(wombat%id_mesassizoo, wombat%mesassizoo, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_mesexcrphy > 0) &
      used = g_send_data(wombat%id_mesexcrphy, wombat%mesexcrphy, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_mesexcrdia > 0) &
      used = g_send_data(wombat%id_mesexcrdia, wombat%mesexcrdia, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_mesexcrsdet > 0) &
      used = g_send_data(wombat%id_mesexcrsdet, wombat%mesexcrsdet, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_mesexcrldet > 0) &
      used = g_send_data(wombat%id_mesexcrldet, wombat%mesexcrldet, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_mesexcrzoo > 0) &
      used = g_send_data(wombat%id_mesexcrzoo, wombat%mesexcrzoo, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_mesegesphy > 0) &
      used = g_send_data(wombat%id_mesegesphy, wombat%mesegesphy, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_mesegesdia > 0) &
      used = g_send_data(wombat%id_mesegesdia, wombat%mesegesdia, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_mesegessdet > 0) &
      used = g_send_data(wombat%id_mesegessdet, wombat%mesegessdet, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_mesegesldet > 0) &
      used = g_send_data(wombat%id_mesegesldet, wombat%mesegesldet, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_mesegeszoo > 0) &
      used = g_send_data(wombat%id_mesegeszoo, wombat%mesegeszoo, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_reminrpoc > 0) &
      used = g_send_data(wombat%id_reminrpoc, wombat%reminrpoc, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_reminrdoc > 0) &
      used = g_send_data(wombat%id_reminrdoc, wombat%reminrdoc, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_docremi > 0) &
      used = g_send_data(wombat%id_docremi, wombat%docremi, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_sdetremi > 0) &
      used = g_send_data(wombat%id_sdetremi, wombat%sdetremi, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_ldetremi > 0) &
      used = g_send_data(wombat%id_ldetremi, wombat%ldetremi, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_sdetferemi > 0) &
      used = g_send_data(wombat%id_sdetferemi, wombat%sdetferemi, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_ldetferemi > 0) &
      used = g_send_data(wombat%id_ldetferemi, wombat%ldetferemi, model_time, &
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

    if (wombat%id_mesdiss > 0) &
      used = g_send_data(wombat%id_mesdiss, wombat%mesdiss, model_time, &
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

    if (wombat%id_aoa_loxy > 0) &
      used = g_send_data(wombat%id_aoa_loxy, wombat%aoa_loxy, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_aoa_lnh4 > 0) &
      used = g_send_data(wombat%id_aoa_lnh4, wombat%aoa_lnh4, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_aoa_mu > 0) &
      used = g_send_data(wombat%id_aoa_mu, wombat%aoa_mu, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_aox_lnh4 > 0) &
      used = g_send_data(wombat%id_aox_lnh4, wombat%aox_lnh4, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_aox_mu > 0) &
      used = g_send_data(wombat%id_aox_mu, wombat%aox_mu, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_nitrfix > 0) &
      used = g_send_data(wombat%id_nitrfix, wombat%nitrfix, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_ammox > 0) &
      used = g_send_data(wombat%id_ammox, wombat%ammox, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_anammox > 0) &
      used = g_send_data(wombat%id_anammox, wombat%anammox, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_sdet_density > 0) &
      used = g_send_data(wombat%id_sdet_density, wombat%sdet_density, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_ldet_density > 0) &
      used = g_send_data(wombat%id_ldet_density, wombat%ldet_density, model_time, &
          rmask=grid_tmask, is_in=isc, js_in=jsc, ks_in=1, ie_in=iec, je_in=jec, ke_in=nk)

    if (wombat%id_det_sed_remin > 0) &
      used = g_send_data(wombat%id_det_sed_remin, wombat%det_sed_remin, model_time, &
          rmask=grid_tmask(:,:,1), is_in=isc, js_in=jsc, ie_in=iec, je_in=jec)

    if (wombat%id_detfe_sed_remin > 0) &
      used = g_send_data(wombat%id_detfe_sed_remin, wombat%detfe_sed_remin, model_time, &
          rmask=grid_tmask(:,:,1), is_in=isc, js_in=jsc, ie_in=iec, je_in=jec)

    if (wombat%id_detsi_sed_remin > 0) &
      used = g_send_data(wombat%id_detsi_sed_remin, wombat%detsi_sed_remin, model_time, &
          rmask=grid_tmask(:,:,1), is_in=isc, js_in=jsc, ie_in=iec, je_in=jec)

    if (wombat%id_det_sed_hydrol > 0) &
      used = g_send_data(wombat%id_det_sed_hydrol, wombat%det_sed_hydrol, model_time, &
          rmask=grid_tmask(:,:,1), is_in=isc, js_in=jsc, ie_in=iec, je_in=jec)

    if (wombat%id_det_sed_denit > 0) &
      used = g_send_data(wombat%id_det_sed_denit, wombat%det_sed_denit * 105.6/122.0, model_time, &
          rmask=grid_tmask(:,:,1), is_in=isc, js_in=jsc, ie_in=iec, je_in=jec)

    if (wombat%id_fdenit > 0) &
      used = g_send_data(wombat%id_fdenit, wombat%fdenit, model_time, &
          rmask=grid_tmask(:,:,1), is_in=isc, js_in=jsc, ie_in=iec, je_in=jec)

    if (wombat%id_caco3_sed_remin > 0) &
      used = g_send_data(wombat%id_caco3_sed_remin, wombat%caco3_sed_remin, model_time, &
          rmask=grid_tmask(:,:,1), is_in=isc, js_in=jsc, ie_in=iec, je_in=jec)

    if (wombat%id_zeuphot > 0) &
      used = g_send_data(wombat%id_zeuphot, wombat%zeuphot, model_time, &
          rmask=grid_tmask(:,:,1), is_in=isc, js_in=jsc, ie_in=iec, je_in=jec)

    if (wombat%id_sdet_radius > 0) &
      used = g_send_data(wombat%id_sdet_radius, wombat%sdet_radius, model_time, &
          rmask=grid_tmask(:,:,1), is_in=isc, js_in=jsc, ie_in=iec, je_in=jec)

    if (wombat%id_ldet_radius > 0) &
      used = g_send_data(wombat%id_ldet_radius, wombat%ldet_radius, model_time, &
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

    if (wombat%id_sednh4 > 0) &
      used = g_send_data(wombat%id_sednh4, wombat%sednh4, model_time, &
          rmask=grid_tmask(:,:,1), is_in=isc, js_in=jsc, ie_in=iec, je_in=jec)

    if (wombat%id_sedsil > 0) &
      used = g_send_data(wombat%id_sedsil, wombat%sedsil, model_time, &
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

  end subroutine generic_WOMBATmid_update_from_source

  !#######################################################################
  !
  ! <SUBROUTINE NAME="generic_WOMBATmid_set_boundary_values">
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
  !   call generic_WOMBATmid_set_boundary_values(tracer_list, SST, SSS, rho, ilb, jlb, tau, dzt)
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
  subroutine generic_WOMBATmid_set_boundary_values(tracer_list, SST, SSS, rho, ilb, jlb, tau, dzt)
    type(g_tracer_type), pointer, intent(in)           :: tracer_list
    real, dimension(ilb:,jlb:), intent(in)             :: SST, SSS
    real, dimension(ilb:,jlb:,:,:), intent(in)         :: rho
    integer, intent(in)                                :: ilb, jlb, tau
    real, dimension(ilb:,jlb:,:), optional, intent(in) :: dzt

    integer                                 :: isc, iec, jsc, jec, isd, ied, jsd, jed, nk, ntau, i, j
    real                                    :: sal, ST, o2_solubility
    real                                    :: tt, tk, tk100, ts, ts2, ts3, ts4, ts5
    real                                    :: mmol_m3_to_mol_kg
    real, dimension(:,:,:), pointer         :: grid_tmask
    character(len=fm_string_len), parameter :: sub_name = 'generic_WOMBATmid_set_boundary_values'

    ! Get the necessary properties
    call g_tracer_get_common(isc, iec, jsc, jec, isd, ied, jsd, jed, nk, ntau, &
        grid_tmask=grid_tmask)

    call g_tracer_get_pointer(tracer_list, 'o2', 'field', wombat%p_o2)

    ! Some unit conversion factors
    mmol_m3_to_mol_kg = 1.e-3 / wombat%Rho_0

    ! nnz: Since the generic_WOMBATmid_update_from_source() subroutine is called by this time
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
      call g_tracer_get_pointer(tracer_list, 'sil', 'field', wombat%p_sil) ! [mol/kg]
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
          max(0.0, wombat%p_sil(:,:,1,tau)), &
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
      ! *** PJB & DTS : Also note that Garcia & Gordon (1992) solve
      !     their polynomial for the concentration of O2 in mol/kg,
      !     which already includes the atm-1 concentration (0.20946)
      !
      ! o2_solubility is defined between T(freezing) <= T <= 40 deg C and
      !                                   0 permil <= S <= 42 permil
      ! We impose these bounds here.
      !
      ! check value: T = 10 deg C, S = 35 permil,
      !              o2_solubility = 0.282015 / 0.20946 mol m-3
      !-----------------------------------------------------------------------
      sal = SSS(i,j) ; ST = SST(i,j)

      ! jgj 2015/05/14 impose temperature and salinity bounds for o2sat
      sal = min(42.0, max(0.0, sal))
      tt = 298.15 - min(40.0, max(0.0, ST))
      tk = 273.15 + min(40.0, max(0.0, ST))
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

  end subroutine generic_WOMBATmid_set_boundary_values

  !#######################################################################
  !
  ! <SUBROUTINE NAME="generic_WOMBATmid_end">
  !  <OVERVIEW>
  !   End the module.
  !  </OVERVIEW>
  !
  !  <DESCRIPTION>
  !   Deallocate all work arrays
  !  </DESCRIPTION>
  !
  !  <TEMPLATE>
  !   call generic_WOMBATmid_end
  !  </TEMPLATE>
  ! </SUBROUTINE>
  !
  subroutine generic_WOMBATmid_end
    character(len=fm_string_len), parameter :: sub_name = 'generic_WOMBATmid_end'

    call user_deallocate_arrays

  end subroutine generic_WOMBATmid_end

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
    allocate(wombat%co2_csurf(isd:ied, jsd:jed)); wombat%co2_csurf(:,:)=0.0
    allocate(wombat%co2_alpha(isd:ied, jsd:jed)); wombat%co2_alpha(:,:)=0.0
    allocate(wombat%co2_sc_no(isd:ied, jsd:jed)); wombat%co2_sc_no(:,:)=0.0
    allocate(wombat%pco2_csurf(isd:ied, jsd:jed)); wombat%pco2_csurf(:,:)=0.0
    allocate(wombat%o2_csurf(isd:ied, jsd:jed)); wombat%o2_csurf(:,:)=0.0
    allocate(wombat%o2_alpha(isd:ied, jsd:jed)); wombat%o2_alpha(:,:)=0.0
    allocate(wombat%o2_sc_no(isd:ied, jsd:jed)); wombat%o2_sc_no(:,:)=0.0
    allocate(wombat%no3_vstf(isd:ied, jsd:jed)); wombat%no3_vstf(:,:)=0.0
    allocate(wombat%nh4_vstf(isd:ied, jsd:jed)); wombat%nh4_vstf(:,:)=0.0
    allocate(wombat%dic_vstf(isd:ied, jsd:jed)); wombat%dic_vstf(:,:)=0.0
    allocate(wombat%alk_vstf(isd:ied, jsd:jed)); wombat%alk_vstf(:,:)=0.0

    allocate(wombat%b_doc(isd:ied, jsd:jed)); wombat%b_doc(:,:)=0.0
    allocate(wombat%b_no3(isd:ied, jsd:jed)); wombat%b_no3(:,:)=0.0
    allocate(wombat%b_nh4(isd:ied, jsd:jed)); wombat%b_nh4(:,:)=0.0
    allocate(wombat%b_o2(isd:ied, jsd:jed)); wombat%b_o2(:,:)=0.0
    allocate(wombat%b_dic(isd:ied, jsd:jed)); wombat%b_dic(:,:)=0.0
    if (do_tracer_dicr) then
      allocate(wombat%b_dicr(isd:ied, jsd:jed)); wombat%b_dicr(:,:)=0.0
    endif
    allocate(wombat%b_fe(isd:ied, jsd:jed)); wombat%b_fe(:,:)=0.0
    allocate(wombat%b_sil(isd:ied, jsd:jed)); wombat%b_sil(:,:)=0.0
    allocate(wombat%b_alk(isd:ied, jsd:jed)); wombat%b_alk(:,:)=0.0

    allocate(wombat%dynvis_sw(isd:ied, jsd:jed, 1:nk)); wombat%dynvis_sw(:,:,:)=0.0
    allocate(wombat%radbio(isd:ied, jsd:jed, 1:nk)); wombat%radbio(:,:,:)=0.0
    allocate(wombat%radmid(isd:ied, jsd:jed, 1:nk)); wombat%radmid(:,:,:)=0.0
    allocate(wombat%radmld(isd:ied, jsd:jed, 1:nk)); wombat%radmld(:,:,:)=0.0
    allocate(wombat%npp3d(isd:ied, jsd:jed, 1:nk)); wombat%npp3d(:,:,:)=0.0
    allocate(wombat%rpp3d(isd:ied, jsd:jed, 1:nk)); wombat%rpp3d(:,:,:)=0.0
    allocate(wombat%zsp3d(isd:ied, jsd:jed, 1:nk)); wombat%zsp3d(:,:,:)=0.0
    allocate(wombat%npp2d(isd:ied, jsd:jed)); wombat%npp2d(:,:)=0.0
    allocate(wombat%rpp2d(isd:ied, jsd:jed)); wombat%rpp2d(:,:)=0.0
    allocate(wombat%zsp2d(isd:ied, jsd:jed)); wombat%zsp2d(:,:)=0.0
    allocate(wombat%phy_mumax(isd:ied, jsd:jed, 1:nk)); wombat%phy_mumax(:,:,:)=0.0
    allocate(wombat%phy_mu(isd:ied, jsd:jed, 1:nk)); wombat%phy_mu(:,:,:)=0.0
    allocate(wombat%pchl_mu(isd:ied, jsd:jed, 1:nk)); wombat%pchl_mu(:,:,:)=0.0
    allocate(wombat%phy_kni(isd:ied, jsd:jed, 1:nk)); wombat%phy_kni(:,:,:)=0.0
    allocate(wombat%phy_kfe(isd:ied, jsd:jed, 1:nk)); wombat%phy_kfe(:,:,:)=0.0
    allocate(wombat%phy_lpar(isd:ied, jsd:jed, 1:nk)); wombat%phy_lpar(:,:,:)=0.0
    allocate(wombat%phy_lnit(isd:ied, jsd:jed, 1:nk)); wombat%phy_lnit(:,:,:)=0.0
    allocate(wombat%phy_lnh4(isd:ied, jsd:jed, 1:nk)); wombat%phy_lnh4(:,:,:)=0.0
    allocate(wombat%phy_lno3(isd:ied, jsd:jed, 1:nk)); wombat%phy_lno3(:,:,:)=0.0
    allocate(wombat%phy_lfer(isd:ied, jsd:jed, 1:nk)); wombat%phy_lfer(:,:,:)=0.0
    allocate(wombat%phy_dfeupt(isd:ied, jsd:jed, 1:nk)); wombat%phy_dfeupt(:,:,:)=0.0
    allocate(wombat%dia_mumax(isd:ied, jsd:jed, 1:nk)); wombat%dia_mumax(:,:,:)=0.0
    allocate(wombat%dia_mu(isd:ied, jsd:jed, 1:nk)); wombat%dia_mu(:,:,:)=0.0
    allocate(wombat%dchl_mu(isd:ied, jsd:jed, 1:nk)); wombat%dchl_mu(:,:,:)=0.0
    allocate(wombat%dia_kni(isd:ied, jsd:jed, 1:nk)); wombat%dia_kni(:,:,:)=0.0
    allocate(wombat%dia_kfe(isd:ied, jsd:jed, 1:nk)); wombat%dia_kfe(:,:,:)=0.0
    allocate(wombat%dia_ksi(isd:ied, jsd:jed, 1:nk)); wombat%dia_ksi(:,:,:)=0.0
    allocate(wombat%dia_lpar(isd:ied, jsd:jed, 1:nk)); wombat%dia_lpar(:,:,:)=0.0
    allocate(wombat%dia_lnit(isd:ied, jsd:jed, 1:nk)); wombat%dia_lnit(:,:,:)=0.0
    allocate(wombat%dia_lnh4(isd:ied, jsd:jed, 1:nk)); wombat%dia_lnh4(:,:,:)=0.0
    allocate(wombat%dia_lno3(isd:ied, jsd:jed, 1:nk)); wombat%dia_lno3(:,:,:)=0.0
    allocate(wombat%dia_lfer(isd:ied, jsd:jed, 1:nk)); wombat%dia_lfer(:,:,:)=0.0
    allocate(wombat%dia_lsil(isd:ied, jsd:jed, 1:nk)); wombat%dia_lsil(:,:,:)=0.0
    allocate(wombat%dia_dfeupt(isd:ied, jsd:jed, 1:nk)); wombat%dia_dfeupt(:,:,:)=0.0
    allocate(wombat%dia_silupt(isd:ied, jsd:jed, 1:nk)); wombat%dia_silupt(:,:,:)=0.0
    allocate(wombat%tri_lfer(isd:ied, jsd:jed, 1:nk)); wombat%tri_lfer(:,:,:)=0.0
    allocate(wombat%tri_lpar(isd:ied, jsd:jed, 1:nk)); wombat%tri_lpar(:,:,:)=0.0
    allocate(wombat%tri_mumax(isd:ied, jsd:jed, 1:nk)); wombat%tri_mumax(:,:,:)=0.0
    allocate(wombat%feIII(isd:ied, jsd:jed, 1:nk)); wombat%feIII(:,:,:)=0.0
    allocate(wombat%sileqc(isd:ied, jsd:jed, 1:nk)); wombat%sileqc(:,:,:)=0.0
    allocate(wombat%disssi(isd:ied, jsd:jed, 1:nk)); wombat%disssi(:,:,:)=0.0
    allocate(wombat%bsidiss(isd:ied, jsd:jed, 1:nk)); wombat%bsidiss(:,:,:)=0.0
    allocate(wombat%felig(isd:ied, jsd:jed, 1:nk)); wombat%felig(:,:,:)=0.0
    allocate(wombat%ligK(isd:ied, jsd:jed, 1:nk)); wombat%ligK(:,:,:)=0.0
    allocate(wombat%fecol(isd:ied, jsd:jed, 1:nk)); wombat%fecol(:,:,:)=0.0
    allocate(wombat%fescasafe(isd:ied, jsd:jed, 1:nk)); wombat%fescasafe(:,:,:)=0.0
    allocate(wombat%fescalafe(isd:ied, jsd:jed, 1:nk)); wombat%fescalafe(:,:,:)=0.0
    allocate(wombat%fecoag2safe(isd:ied, jsd:jed, 1:nk)); wombat%fecoag2safe(:,:,:)=0.0
    allocate(wombat%fecoag2lafe(isd:ied, jsd:jed, 1:nk)); wombat%fecoag2lafe(:,:,:)=0.0
    allocate(wombat%safediss(isd:ied, jsd:jed, 1:nk)); wombat%safediss(:,:,:)=0.0
    allocate(wombat%lafediss(isd:ied, jsd:jed, 1:nk)); wombat%lafediss(:,:,:)=0.0
    allocate(wombat%fesources(isd:ied, jsd:jed, 1:nk)); wombat%fesources(:,:,:)=0.0
    allocate(wombat%fefloorsrc(isd:ied, jsd:jed, 1:nk)); wombat%fefloorsrc(:,:,:)=0.0
    allocate(wombat%fesinks(isd:ied, jsd:jed, 1:nk)); wombat%fesinks(:,:,:)=0.0
    allocate(wombat%phy_feupreg(isd:ied, jsd:jed, 1:nk)); wombat%phy_feupreg(:,:,:)=0.0
    allocate(wombat%phy_fedoreg(isd:ied, jsd:jed, 1:nk)); wombat%phy_fedoreg(:,:,:)=0.0
    allocate(wombat%phygrow(isd:ied, jsd:jed, 1:nk)); wombat%phygrow(:,:,:)=0.0
    allocate(wombat%phydoc(isd:ied, jsd:jed, 1:nk)); wombat%phydoc(:,:,:)=0.0
    allocate(wombat%phymorl(isd:ied, jsd:jed, 1:nk)); wombat%phymorl(:,:,:)=0.0
    allocate(wombat%phymorq(isd:ied, jsd:jed, 1:nk)); wombat%phymorq(:,:,:)=0.0
    allocate(wombat%dia_feupreg(isd:ied, jsd:jed, 1:nk)); wombat%dia_feupreg(:,:,:)=0.0
    allocate(wombat%dia_fedoreg(isd:ied, jsd:jed, 1:nk)); wombat%dia_fedoreg(:,:,:)=0.0
    allocate(wombat%dia_sidoreg(isd:ied, jsd:jed, 1:nk)); wombat%dia_sidoreg(:,:,:)=0.0
    allocate(wombat%diagrow(isd:ied, jsd:jed, 1:nk)); wombat%diagrow(:,:,:)=0.0
    allocate(wombat%diadoc(isd:ied, jsd:jed, 1:nk)); wombat%diadoc(:,:,:)=0.0
    allocate(wombat%diamorl(isd:ied, jsd:jed, 1:nk)); wombat%diamorl(:,:,:)=0.0
    allocate(wombat%diamorq(isd:ied, jsd:jed, 1:nk)); wombat%diamorq(:,:,:)=0.0
    allocate(wombat%zooeps(isd:ied, jsd:jed, 1:nk)); wombat%zooeps(:,:,:)=0.0
    allocate(wombat%zooprefphy(isd:ied, jsd:jed, 1:nk)); wombat%zooprefphy(:,:,:)=0.0
    allocate(wombat%zooprefdia(isd:ied, jsd:jed, 1:nk)); wombat%zooprefdia(:,:,:)=0.0
    allocate(wombat%zooprefsdet(isd:ied, jsd:jed, 1:nk)); wombat%zooprefsdet(:,:,:)=0.0
    allocate(wombat%zoograzphy(isd:ied, jsd:jed, 1:nk)); wombat%zoograzphy(:,:,:)=0.0
    allocate(wombat%zoograzdia(isd:ied, jsd:jed, 1:nk)); wombat%zoograzdia(:,:,:)=0.0
    allocate(wombat%zoograzsdet(isd:ied, jsd:jed, 1:nk)); wombat%zoograzsdet(:,:,:)=0.0
    allocate(wombat%zoomorl(isd:ied, jsd:jed, 1:nk)); wombat%zoomorl(:,:,:)=0.0
    allocate(wombat%zoomorq(isd:ied, jsd:jed, 1:nk)); wombat%zoomorq(:,:,:)=0.0
    allocate(wombat%zooassiphy(isd:ied, jsd:jed, 1:nk)); wombat%zooassiphy(:,:,:)=0.0
    allocate(wombat%zooassidia(isd:ied, jsd:jed, 1:nk)); wombat%zooassidia(:,:,:)=0.0
    allocate(wombat%zooassisdet(isd:ied, jsd:jed, 1:nk)); wombat%zooassisdet(:,:,:)=0.0
    allocate(wombat%zooexcrphy(isd:ied, jsd:jed, 1:nk)); wombat%zooexcrphy(:,:,:)=0.0
    allocate(wombat%zooexcrdia(isd:ied, jsd:jed, 1:nk)); wombat%zooexcrdia(:,:,:)=0.0
    allocate(wombat%zooexcrsdet(isd:ied, jsd:jed, 1:nk)); wombat%zooexcrsdet(:,:,:)=0.0
    allocate(wombat%zooegesphy(isd:ied, jsd:jed, 1:nk)); wombat%zooegesphy(:,:,:)=0.0
    allocate(wombat%zooegesdia(isd:ied, jsd:jed, 1:nk)); wombat%zooegesdia(:,:,:)=0.0
    allocate(wombat%zooegessdet(isd:ied, jsd:jed, 1:nk)); wombat%zooegessdet(:,:,:)=0.0
    allocate(wombat%meseps(isd:ied, jsd:jed, 1:nk)); wombat%meseps(:,:,:)=0.0
    allocate(wombat%mesprefphy(isd:ied, jsd:jed, 1:nk)); wombat%mesprefphy(:,:,:)=0.0
    allocate(wombat%mesprefdia(isd:ied, jsd:jed, 1:nk)); wombat%mesprefdia(:,:,:)=0.0
    allocate(wombat%mesprefsdet(isd:ied, jsd:jed, 1:nk)); wombat%mesprefsdet(:,:,:)=0.0
    allocate(wombat%mesprefldet(isd:ied, jsd:jed, 1:nk)); wombat%mesprefldet(:,:,:)=0.0
    allocate(wombat%mesprefzoo(isd:ied, jsd:jed, 1:nk)); wombat%mesprefzoo(:,:,:)=0.0
    allocate(wombat%mesgrazphy(isd:ied, jsd:jed, 1:nk)); wombat%mesgrazphy(:,:,:)=0.0
    allocate(wombat%mesgrazdia(isd:ied, jsd:jed, 1:nk)); wombat%mesgrazdia(:,:,:)=0.0
    allocate(wombat%mesgrazsdet(isd:ied, jsd:jed, 1:nk)); wombat%mesgrazsdet(:,:,:)=0.0
    allocate(wombat%mesgrazldet(isd:ied, jsd:jed, 1:nk)); wombat%mesgrazldet(:,:,:)=0.0
    allocate(wombat%mesgrazzoo(isd:ied, jsd:jed, 1:nk)); wombat%mesgrazzoo(:,:,:)=0.0
    allocate(wombat%mesmorl(isd:ied, jsd:jed, 1:nk)); wombat%mesmorl(:,:,:)=0.0
    allocate(wombat%mesmorq(isd:ied, jsd:jed, 1:nk)); wombat%mesmorq(:,:,:)=0.0
    allocate(wombat%mesassiphy(isd:ied, jsd:jed, 1:nk)); wombat%mesassiphy(:,:,:)=0.0
    allocate(wombat%mesassidia(isd:ied, jsd:jed, 1:nk)); wombat%mesassidia(:,:,:)=0.0
    allocate(wombat%mesassisdet(isd:ied, jsd:jed, 1:nk)); wombat%mesassisdet(:,:,:)=0.0
    allocate(wombat%mesassildet(isd:ied, jsd:jed, 1:nk)); wombat%mesassildet(:,:,:)=0.0
    allocate(wombat%mesassizoo(isd:ied, jsd:jed, 1:nk)); wombat%mesassizoo(:,:,:)=0.0
    allocate(wombat%mesexcrphy(isd:ied, jsd:jed, 1:nk)); wombat%mesexcrphy(:,:,:)=0.0
    allocate(wombat%mesexcrdia(isd:ied, jsd:jed, 1:nk)); wombat%mesexcrdia(:,:,:)=0.0
    allocate(wombat%mesexcrsdet(isd:ied, jsd:jed, 1:nk)); wombat%mesexcrsdet(:,:,:)=0.0
    allocate(wombat%mesexcrldet(isd:ied, jsd:jed, 1:nk)); wombat%mesexcrldet(:,:,:)=0.0
    allocate(wombat%mesexcrzoo(isd:ied, jsd:jed, 1:nk)); wombat%mesexcrzoo(:,:,:)=0.0
    allocate(wombat%mesegesphy(isd:ied, jsd:jed, 1:nk)); wombat%mesegesphy(:,:,:)=0.0
    allocate(wombat%mesegesdia(isd:ied, jsd:jed, 1:nk)); wombat%mesegesdia(:,:,:)=0.0
    allocate(wombat%mesegessdet(isd:ied, jsd:jed, 1:nk)); wombat%mesegessdet(:,:,:)=0.0
    allocate(wombat%mesegesldet(isd:ied, jsd:jed, 1:nk)); wombat%mesegesldet(:,:,:)=0.0
    allocate(wombat%mesegeszoo(isd:ied, jsd:jed, 1:nk)); wombat%mesegeszoo(:,:,:)=0.0
    allocate(wombat%reminrpoc(isd:ied, jsd:jed, 1:nk)); wombat%reminrpoc(:,:,:)=0.0
    allocate(wombat%reminrdoc(isd:ied, jsd:jed, 1:nk)); wombat%reminrdoc(:,:,:)=0.0
    allocate(wombat%docremi(isd:ied, jsd:jed, 1:nk)); wombat%docremi(:,:,:)=0.0
    allocate(wombat%sdetremi(isd:ied, jsd:jed, 1:nk)); wombat%sdetremi(:,:,:)=0.0
    allocate(wombat%ldetremi(isd:ied, jsd:jed, 1:nk)); wombat%ldetremi(:,:,:)=0.0
    allocate(wombat%sdetferemi(isd:ied, jsd:jed, 1:nk)); wombat%sdetferemi(:,:,:)=0.0
    allocate(wombat%ldetferemi(isd:ied, jsd:jed, 1:nk)); wombat%ldetferemi(:,:,:)=0.0
    allocate(wombat%pic2poc(isd:ied, jsd:jed, 1:nk)); wombat%pic2poc(:,:,:)=0.0
    allocate(wombat%dissratcal(isd:ied, jsd:jed, 1:nk)); wombat%dissratcal(:,:,:)=0.0
    allocate(wombat%dissratara(isd:ied, jsd:jed, 1:nk)); wombat%dissratara(:,:,:)=0.0
    allocate(wombat%dissratpoc(isd:ied, jsd:jed, 1:nk)); wombat%dissratpoc(:,:,:)=0.0
    allocate(wombat%zoodiss(isd:ied, jsd:jed, 1:nk)); wombat%zoodiss(:,:,:)=0.0
    allocate(wombat%mesdiss(isd:ied, jsd:jed, 1:nk)); wombat%mesdiss(:,:,:)=0.0
    allocate(wombat%caldiss(isd:ied, jsd:jed, 1:nk)); wombat%caldiss(:,:,:)=0.0
    allocate(wombat%aradiss(isd:ied, jsd:jed, 1:nk)); wombat%aradiss(:,:,:)=0.0
    allocate(wombat%pocdiss(isd:ied, jsd:jed, 1:nk)); wombat%pocdiss(:,:,:)=0.0
    allocate(wombat%aoa_loxy(isd:ied, jsd:jed, 1:nk)); wombat%aoa_loxy(:,:,:)=0.0
    allocate(wombat%aoa_lnh4(isd:ied, jsd:jed, 1:nk)); wombat%aoa_lnh4(:,:,:)=0.0
    allocate(wombat%aoa_mu(isd:ied, jsd:jed, 1:nk)); wombat%aoa_mu(:,:,:)=0.0
    allocate(wombat%aox_lnh4(isd:ied, jsd:jed, 1:nk)); wombat%aox_lnh4(:,:,:)=0.0
    allocate(wombat%aox_mu(isd:ied, jsd:jed, 1:nk)); wombat%aox_mu(:,:,:)=0.0
    allocate(wombat%nitrfix(isd:ied, jsd:jed, 1:nk)); wombat%nitrfix(:,:,:)=0.0
    allocate(wombat%ammox(isd:ied, jsd:jed, 1:nk)); wombat%ammox(:,:,:)=0.0
    allocate(wombat%anammox(isd:ied, jsd:jed, 1:nk)); wombat%anammox(:,:,:)=0.0
    allocate(wombat%det_sed_remin(isd:ied, jsd:jed)); wombat%det_sed_remin(:,:)=0.0
    allocate(wombat%det_sed_denit(isd:ied, jsd:jed)); wombat%det_sed_denit(:,:)=0.0
    allocate(wombat%det_sed_hydrol(isd:ied, jsd:jed)); wombat%det_sed_hydrol(:,:)=0.0
    allocate(wombat%det_sed_burial(isd:ied, jsd:jed)); wombat%det_sed_burial(:,:)=0.0
    allocate(wombat%sdet_btm(isd:ied, jsd:jed)); wombat%sdet_btm(:,:)=0.0
    allocate(wombat%ldet_btm(isd:ied, jsd:jed)); wombat%ldet_btm(:,:)=0.0
    allocate(wombat%fbury(isd:ied, jsd:jed)); wombat%fbury(:,:)=0.0
    allocate(wombat%ffebury(isd:ied, jsd:jed)); wombat%ffebury(:,:)=0.0
    allocate(wombat%fdenit(isd:ied, jsd:jed)); wombat%fdenit(:,:)=0.0
    allocate(wombat%detfe_sed_remin(isd:ied, jsd:jed)); wombat%detfe_sed_remin(:,:)=0.0
    allocate(wombat%detfe_sed_burial(isd:ied, jsd:jed)); wombat%detfe_sed_burial(:,:)=0.0
    allocate(wombat%detsi_sed_remin(isd:ied, jsd:jed)); wombat%detsi_sed_remin(:,:)=0.0
    allocate(wombat%detsi_sed_burial(isd:ied, jsd:jed)); wombat%detsi_sed_burial(:,:)=0.0
    allocate(wombat%sdetfe_btm(isd:ied, jsd:jed)); wombat%sdetfe_btm(:,:)=0.0
    allocate(wombat%ldetfe_btm(isd:ied, jsd:jed)); wombat%ldetfe_btm(:,:)=0.0
    allocate(wombat%ldetsi_btm(isd:ied, jsd:jed)); wombat%ldetsi_btm(:,:)=0.0
    allocate(wombat%caco3_sed_remin(isd:ied, jsd:jed)); wombat%caco3_sed_remin(:,:)=0.0
    allocate(wombat%caco3_sed_burial(isd:ied, jsd:jed)); wombat%caco3_sed_burial(:,:)=0.0
    allocate(wombat%caco3_btm(isd:ied, jsd:jed)); wombat%caco3_btm(:,:)=0.0
    allocate(wombat%safe_btm(isd:ied, jsd:jed)); wombat%safe_btm(:,:)=0.0
    allocate(wombat%lafe_btm(isd:ied, jsd:jed)); wombat%lafe_btm(:,:)=0.0
    allocate(wombat%safe_burial(isd:ied, jsd:jed)); wombat%safe_burial(:,:)=0.0
    allocate(wombat%lafe_burial(isd:ied, jsd:jed)); wombat%lafe_burial(:,:)=0.0
    allocate(wombat%zw(isd:ied, jsd:jed, 1:nk)); wombat%zw(:,:,:)=0.0
    allocate(wombat%zm(isd:ied, jsd:jed, 1:nk)); wombat%zm(:,:,:)=0.0
    allocate(wombat%sdet_density(isd:ied, jsd:jed, 1:nk)); wombat%sdet_density(:,:,:)=0.0
    allocate(wombat%ldet_density(isd:ied, jsd:jed, 1:nk)); wombat%ldet_density(:,:,:)=0.0

    allocate(wombat%zeuphot(isd:ied, jsd:jed)); wombat%zeuphot(:,:)=0.0
    allocate(wombat%sdet_radius(isd:ied, jsd:jed)); wombat%sdet_radius(:,:)=0.0
    allocate(wombat%ldet_radius(isd:ied, jsd:jed)); wombat%ldet_radius(:,:)=0.0
    allocate(wombat%seddep(isd:ied, jsd:jed)); wombat%seddep(:,:)=0.0
    allocate(wombat%sedmask(isd:ied, jsd:jed)); wombat%sedmask(:,:)=0.0
    allocate(wombat%sedtemp(isd:ied, jsd:jed)); wombat%sedtemp(:,:)=0.0
    allocate(wombat%sedsalt(isd:ied, jsd:jed)); wombat%sedsalt(:,:)=0.0
    allocate(wombat%sedno3(isd:ied, jsd:jed)); wombat%sedno3(:,:)=0.0
    allocate(wombat%sednh4(isd:ied, jsd:jed)); wombat%sednh4(:,:)=0.0
    allocate(wombat%sedsil(isd:ied, jsd:jed)); wombat%sedsil(:,:)=0.0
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
        wombat%nh4_vstf, &
        wombat%dic_vstf, &
        wombat%alk_vstf)


    deallocate( &
        wombat%b_doc, &
        wombat%b_no3, &
        wombat%b_nh4, &
        wombat%b_o2, &
        wombat%b_dic, &
        wombat%b_fe, &
        wombat%b_sil, &
        wombat%b_alk)
    if (do_tracer_dicr) deallocate(wombat%b_dicr)

    deallocate( &
        wombat%radbio, &
        wombat%radmid, &
        wombat%radmld, &
        wombat%zsp3d, &
        wombat%rpp3d, &
        wombat%npp3d, &
        wombat%npp2d, &
        wombat%rpp2d, &
        wombat%zsp2d, &
        wombat%phy_mumax, &
        wombat%phy_mu, &
        wombat%pchl_mu, &
        wombat%phy_kni, &
        wombat%phy_kfe, &
        wombat%phy_lpar, &
        wombat%phy_lnit, &
        wombat%phy_lnh4, &
        wombat%phy_lno3, &
        wombat%phy_lfer, &
        wombat%phy_dfeupt, &
        wombat%dia_mumax, &
        wombat%dia_mu, &
        wombat%dchl_mu, &
        wombat%dia_kni, &
        wombat%dia_kfe, &
        wombat%dia_ksi, &
        wombat%dia_lpar, &
        wombat%dia_lnit, &
        wombat%dia_lnh4, &
        wombat%dia_lno3, &
        wombat%dia_lfer, &
        wombat%dia_lsil, &
        wombat%dia_dfeupt, &
        wombat%dia_silupt, &
        wombat%tri_lfer, &
        wombat%tri_lpar, &
        wombat%tri_mumax, &
        wombat%feIII, &
        wombat%sileqc, &
        wombat%disssi, &
        wombat%bsidiss, &
        wombat%felig, &
        wombat%ligK, &
        wombat%fecol, &
        wombat%fescasafe, &
        wombat%fescalafe, &
        wombat%fecoag2safe, &
        wombat%fecoag2lafe, &
        wombat%safediss, &
        wombat%lafediss, &
        wombat%fesources, &
        wombat%fefloorsrc, &
        wombat%fesinks, &
        wombat%phy_feupreg, &
        wombat%phy_fedoreg, &
        wombat%phygrow, &
        wombat%phydoc, &
        wombat%phymorl, &
        wombat%phymorq, &
        wombat%dia_feupreg, &
        wombat%dia_fedoreg, &
        wombat%dia_sidoreg, &
        wombat%diagrow, &
        wombat%diadoc, &
        wombat%diamorl, &
        wombat%diamorq, &
        wombat%zooeps, &
        wombat%zooprefphy, &
        wombat%zooprefdia, &
        wombat%zooprefsdet, &
        wombat%zoograzphy, &
        wombat%zoograzdia, &
        wombat%zoograzsdet, &
        wombat%zoomorl, &
        wombat%zoomorq, &
        wombat%zooassiphy, &
        wombat%zooassidia, &
        wombat%zooassisdet, &
        wombat%zooexcrphy, &
        wombat%zooexcrdia, &
        wombat%zooexcrsdet, &
        wombat%zooegesphy, &
        wombat%zooegesdia, &
        wombat%zooegessdet, &
        wombat%meseps, &
        wombat%mesprefphy, &
        wombat%mesprefdia, &
        wombat%mesprefsdet, &
        wombat%mesprefldet, &
        wombat%mesprefzoo, &
        wombat%mesgrazphy, &
        wombat%mesgrazdia, &
        wombat%mesgrazsdet, &
        wombat%mesgrazldet, &
        wombat%mesgrazzoo, &
        wombat%mesmorl, &
        wombat%mesmorq, &
        wombat%mesassiphy, &
        wombat%mesassidia, &
        wombat%mesassisdet, &
        wombat%mesassildet, &
        wombat%mesassizoo, &
        wombat%mesexcrphy, &
        wombat%mesexcrdia, &
        wombat%mesexcrsdet, &
        wombat%mesexcrldet, &
        wombat%mesexcrzoo, &
        wombat%mesegesphy, &
        wombat%mesegesdia, &
        wombat%mesegessdet, &
        wombat%mesegesldet, &
        wombat%mesegeszoo, &
        wombat%reminrpoc, &
        wombat%reminrdoc, &
        wombat%docremi, &
        wombat%sdetremi, &
        wombat%ldetremi, &
        wombat%sdetferemi, &
        wombat%ldetferemi, &
        wombat%pic2poc, &
        wombat%dissratcal, &
        wombat%dissratara, &
        wombat%dissratpoc, &
        wombat%zoodiss, &
        wombat%mesdiss, &
        wombat%caldiss, &
        wombat%aradiss, &
        wombat%pocdiss, &
        wombat%aoa_loxy, &
        wombat%aoa_lnh4, &
        wombat%aoa_mu, &
        wombat%aox_lnh4, &
        wombat%aox_mu, &
        wombat%nitrfix, &
        wombat%ammox, &
        wombat%anammox, &
        wombat%det_sed_remin, &
        wombat%det_sed_denit, &
        wombat%det_sed_hydrol, &
        wombat%det_sed_burial, &
        wombat%sdet_btm, &
        wombat%ldet_btm, &
        wombat%fbury, &
        wombat%ffebury, &
        wombat%fdenit, &
        wombat%detfe_sed_remin, &
        wombat%detfe_sed_burial, &
        wombat%detsi_sed_remin, &
        wombat%detsi_sed_burial, &
        wombat%sdetfe_btm, &
        wombat%ldetfe_btm, &
        wombat%ldetsi_btm, &
        wombat%caco3_sed_remin, &
        wombat%caco3_sed_burial, &
        wombat%caco3_btm, &
        wombat%safe_btm, &
        wombat%lafe_btm, &
        wombat%safe_burial, &
        wombat%lafe_burial, &
        wombat%dynvis_sw, &
        wombat%zw, &
        wombat%sdet_density, &
        wombat%ldet_density, &
        wombat%zm)

    deallocate( &
        wombat%zeuphot, &
        wombat%sdet_radius, &
        wombat%ldet_radius, &
        wombat%seddep, &
        wombat%sedmask, &
        wombat%sedtemp, &
        wombat%sedsalt, &
        wombat%sedno3, &
        wombat%sednh4, &
        wombat%sedsil, &
        wombat%sedo2, &
        wombat%seddic, &
        wombat%sedalk, &
        wombat%sedhtotal, &
        wombat%sedco3, &
        wombat%sedomega_cal)

  end subroutine user_deallocate_arrays

end module generic_WOMBATmid
