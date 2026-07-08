!------------------------------------------------------------------------------
!                  GEOS-Chem Global Chemical Transport Model                  !
!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: fullchem_RateLawFuncs
!
! !DESCRIPTION: Provides rate-law functions used by the "fullchem" chemical
!  mechanism.  This will be referenced from within subroutine Update_RCONST.
!\\
!\\
! !INTERFACE:
!
MODULE fullchem_RateLawFuncs
!
! !USES:
!
  USE gckpp_Global
  USE gckpp_Parameters
  USE gckpp_Precision
  USE rateLawUtilFuncs

  IMPLICIT NONE
  PUBLIC
!
! !DEFINED PARAMETERS:
!
  ! Indices for aerosol type (1 .. NAEROTYPE=14)
  INTEGER,  PRIVATE, PARAMETER :: DU1            = 1  ! Dust (Reff = 0.151 um)
  INTEGER,  PRIVATE, PARAMETER :: DU2            = 2  ! Dust (Reff = 0.253 um)
  INTEGER,  PRIVATE, PARAMETER :: DU3            = 3  ! Dust (Reff = 0.402 um)
  INTEGER,  PRIVATE, PARAMETER :: DU4            = 4  ! Dust (Reff = 0.818 um)
  INTEGER,  PRIVATE, PARAMETER :: DU5            = 5  ! Dust (Reff = 1.491 um)
  INTEGER,  PRIVATE, PARAMETER :: DU6            = 6  ! Dust (Reff = 2.417 um)
  INTEGER,  PRIVATE, PARAMETER :: DU7            = 7  ! Dust (Reff = 3.721 um)
  INTEGER,  PRIVATE, PARAMETER :: SUL            = 8  ! Tropospheric Sulfate
  INTEGER,  PRIVATE, PARAMETER :: BKC            = 9  ! Black Carbon
  INTEGER,  PRIVATE, PARAMETER :: ORC            = 10 ! Organic Carbon
  INTEGER,  PRIVATE, PARAMETER :: SSA            = 11 ! Accum-mode sea salt
  INTEGER,  PRIVATE, PARAMETER :: SSC            = 12 ! Coarse-mode sea salt
  INTEGER,  PRIVATE, PARAMETER :: SLA            = 13 ! Strat sulfate liq aer
  INTEGER,  PRIVATE, PARAMETER :: IIC            = 14 ! Irregular ice cloud

  ! Indices for Fine and Coarse sea-salt indices
  INTEGER,  PRIVATE, PARAMETER :: SS_FINE        = 1
  INTEGER,  PRIVATE, PARAMETER :: SS_COARSE      = 2

  ! Indices for the KHETI_SLA array
  INTEGER,  PRIVATE, PARAMETER :: N2O5_plus_H2O  = 1
  INTEGER,  PRIVATE, PARAMETER :: N2O5_plus_HCl  = 2  ! KHETI_SLA(2) = 0
  INTEGER,  PRIVATE, PARAMETER :: ClNO3_plus_H2O = 3
  INTEGER,  PRIVATE, PARAMETER :: ClNO3_plus_HCl = 4
  INTEGER,  PRIVATE, PARAMETER :: ClNO3_plus_HBr = 5
  INTEGER,  PRIVATE, PARAMETER :: ClNO3_plus_HI  = 6  ! Inserted here
  INTEGER,  PRIVATE, PARAMETER :: BrNO3_plus_H2O = 7
  INTEGER,  PRIVATE, PARAMETER :: BrNO3_plus_HBr = 8
  INTEGER,  PRIVATE, PARAMETER :: BrNO3_plus_HCl = 9
  INTEGER,  PRIVATE, PARAMETER :: BrNO3_plus_HI  = 10
  INTEGER,  PRIVATE, PARAMETER :: IONO2_plus_H2O = 11
!  INTEGER,  PRIVATE, PARAMETER :: IONO2_plus_HBr = XX currently not doing this in stratosphere
!  INTEGER,  PRIVATE, PARAMETER :: IONO2_plus_HCl = XX currently not doing this in stratosphere
!  INTEGER,  PRIVATE, PARAMETER :: IONO2_plus_HI  = XX currently not doing this in stratosphere
  INTEGER,  PRIVATE, PARAMETER :: HOCl_plus_HCl  = 12
  INTEGER,  PRIVATE, PARAMETER :: HOCl_plus_HBr  = 13
  INTEGER,  PRIVATE, PARAMETER :: HOBr_plus_HCl  = 14
  INTEGER,  PRIVATE, PARAMETER :: HOBr_plus_HBr  = 15 ! Adjusted the numbering



  ! Critical RH [%] for uptake of GLYX, MGLYX, and GLYC:
  REAL(dp), PRIVATE, PARAMETER :: CRITRH         = 35.0_dp

  ! Conversion factor from atm to bar
  REAL(dp), PRIVATE, PARAMETER :: CON_ATM_BAR    = 1.0_dp / 1.01325_dp

  ! Reference temperature used in Henry's law
  REAL(dp), PRIVATE, PARAMETER :: INV_T298       = 1.0_dp / 298.15_dp
!
! !REFERENCES:
!  Eastham et al., Development and evaluation of the unified tropospheric-
!    stratospheric chemistry extension (UCX) for the global chemistry-transport
!    model GEOS-Chem, Atmos. Env., doi:10.1016/j.atmosenv.2014.02.001, 2014.
!  Fisher et al, Organic nitrate chemistry and its implications for nitrogen
!    budgets in an isoprene- and monoterpene-rich atmosphere: constraints from
!    aircraft (SEAC4RS) and ground-based (SOAS) observations in the Southeast
!    US. Atmos. Chem. Phys., 16, 2961-1.02990, 2016.
!  Holmes, C.D., Bertram, T. H., Confer, K. L., Ronan, A. C., Wirks, C. K.,
!    Graham, K. A., Shah, V. (2019) The role of clouds in the tropospheric
!    NOx cycle: a new modeling approach for cloud chemistry and its global
!    implications, Geophys. Res. Lett. 46, 4980-4990,
!    https://doi.org/10.1029/2019GL081990
!  Marais et al., Aqueous-phase mechanism for secondary organic aerosol
!    formation from isoprene: application to the southeast United States and
!    co-benefit of SO2 emission controls, Atmos. Chem. Phys., 16, 1603-1618,
!    doi:10.5194/acp-16-1603-2016, 2016.
!  Parrella et al, Tropospheric bromine chemistry: implications for present and
!    pre-industrial ozone and mercury, Atmos. Chem. Phys., 12, 6,723-6,740,
!    doi:10.5194/acp-12-6723-2012, 2012.
!  Schmidt, J., et al., “Modelling the observed tropospheric BrO background:
!    Importance of multiphase chemistry & implications for ozone, OH, &
!    mercury”, J Geophys. Res-Atmos., 121, 024229,
!    https://doi.org/10.1002/2015JD024229, 2016.
!  Sherwen, T., et al., Global impacts of tropospheric halogens (Cl, Br, I) on
!    oxidants and composition in GEOS-Chem, Atmos. Chem. Phys., 16, 12239-12271,
!    https://doi.org/10.5194/acp-16-12239-2016, 2016.
!EOP
!------------------------------------------------------------------------------
!BOC
CONTAINS

  !#########################################################################
  !#####          RATE-LAW FUNCTIONS FOR GAS-PHASE REACTIONS           #####
  !#####   Some common functions are defined in rateLawUtilFuncs.F90   #####
  !#########################################################################
  FUNCTION GCARR_HIO3( a0, b0, c0 ) RESULT( k )
    ! Arrhenius function, using all 3 terms.
    ! Use this when a0, b0, c0 are all nonzero.
    ! K OH abs rate from Khanniche et al. 2017
    !
    REAL(dp), INTENT(IN) :: a0, b0, c0
    REAL(dp)             :: k
    !
    ! a0 = 3.16*10**-21
    ! b0 = 2.57
    ! c0 = = E/ R = -96200 (J/mol)/ 8.314 (J/mol K) = -11570K
    ! k units cm**3 / (molec s)
    k = a0 * TEMP**b0 * EXP( c0 / TEMP ) 
  END FUNCTION GCARR_HIO3


  FUNCTION HIO3_SINK( a0 ) RESULT( k )
    ! Nucleation rate (J_1.7) of gaseous HIO3
    ! Temperature-dependent, fitted from He et al., 2021
    ! Leyang, 06/2024
    REAL(dp), INTENT(IN) :: a0
    REAL(dp)             :: k, c_p, ft, u0, v0, k0
    u0  = 87.01_dp
    v0  = 575.65_dp
    c_p = c(ind_HIO3)**4.3
    ft  = exp(u0-v0*(TEMP/1E+3_dp))
    k0  = SafeDiv(c_p*ft, c(ind_HIO3), 1.0e+30_dp) 
    k   = 40.686115_dp*k0
    ! Each nucleus of 1.7nm diameter contains ~40.7 HIO3 molecules
  END FUNCTION HIO3_SINK

  FUNCTION ARRPLUS_ade( a0, d0, e0 ) RESULT( k )
    ! Modified Arrhenius law, skipping computation of EXP( -b0/T )
    ! and ( 300/T )**c0 terms, which evaluate to 1 when b0 = c0 = 0.
    ! This avoids excess CPU cycles. (bmy, 12/18/20)
    !
    ! Used to compute the rate for these reactions:
    !    IHOO1 + IHOO1 = 2MVK  + 2HO2 + 2CH2O
    !    IHOO4 + IHOO4 = 2MACR + 2HO2 + 2CH2O
    !    IHOO1 + IHOO4 = MACR + MVK + 2HO2 + 2CH2O
    !    IHOO1 + IHOO1 = HO2 + HC5A + CO + OH +  MVKHP
    !    IHOO4 + IHOO4 = HO2 + HC5A + CO + OH +  MCRHP
    !    IHOO1 + IHOO4 = HO2 + HC5A + CO + OH +  0.5MVKHP + 0.5MCRHP
    !    IHOO1 + MO2   = MVK + 2HO2 + 2CH2O :
    !    IHOO1 + MO2   = CH2O + 0.5HC5A + 1.5HO2 + 0.5MVKHP + 0.5CO + 0.5OH
    !    IHOO4 + MO2   = MACR + 2HO2 + 2CH2O
    !    IHOO4 + MO2   = CH2O + 0.5HC5A + 1.5HO2 +  0.5MCRHP + 0.5CO + 0.5OH
    !
    REAL(dp), INTENT(IN) :: a0, d0, e0
    REAL(dp)             :: k
    !
    k = a0 * ( d0 + ( TEMP * e0 ) )
    k = MAX( k, 0.0_dp )
  END FUNCTION ARRPLUS_ade

  FUNCTION ARRPLUS_abde( a0, b0, d0, e0 ) RESULT( k )
    ! Modified Arrhenius law, skipping computation of ( T/300 )**c0,
    ! which evaluates to 1 when c0=0.  This avoids excess CPU cycles.
    ! (bmy, 12/18/20)
    !
    ! Used to compute the rate for these reactions:
    !    IHOO1 + HO2 = 0.063MVK + 0.063OH + 0.063HO2 + 0.063CH2O + 0.937RIPA
    !    IHOO1 + HO2 = RIPC
    !    IHOO4 + HO2 = 0.063MACR + 0.063OH + 0.063HO2 + 0.063CH2O + 0.937RIPB
    !    IHOO4 + HO2 = RIPD
    !    IHOO1       = CH2O + OH + MVK
    !    IHOO4       = MACR + OH + CH2O
    !
    REAL(dp), INTENT(IN) :: a0, b0, d0, e0
    REAL(dp)             :: k
    !
    k = a0 * ( d0 + ( TEMP * e0 ) ) * EXP( -b0 / TEMP )
    k = MAX( k, 0.0_dp )
  END FUNCTION ARRPLUS_abde

  FUNCTION TUNPLUS_abcde( a0, b0, c0, d0, e0 ) RESULT( k )
    ! Used to compute the rate for these reactions:
    !    IHOO1 = 1.5OH + ...
    !    IHOO4 = 1.5OH + ...
    !
    REAL(dp), INTENT(IN) :: a0, b0, c0, d0, e0
    REAL(dp)             :: k
    !
    k = a0 * ( d0 + ( TEMP * e0 ) )
    k = k * EXP( b0 / TEMP ) * EXP( c0 / TEMP**3 )
    k = MAX( k, 0.0_dp )
  END FUNCTION TUNPLUS_abcde

  FUNCTION GC_ISO1( a0, b0, c0, d0, e0, f0, g0 ) RESULT( k )
    ! Used to compute the rate for these reactions:
    !    ISOP + OH = LISOPOH + IHOO1
    !    ISOP + OH = LISOPOH + IHOO4
    !
    REAL(dp), INTENT(IN) :: a0, b0, c0, d0, e0, f0, g0
    REAL(dp)             :: k0, k1, k2, k
    !
    k0 = d0 * EXP( e0 / TEMP ) * EXP( 1.0E8_dp / TEMP**3 )
    k1 = f0 * EXP( g0 / TEMP )
    k2 = c0 * k0 / ( k0 + k1 )
    k  = a0 * EXP( b0 / TEMP ) * ( 1.0_dp - k2 )
  END FUNCTION GC_ISO1

  FUNCTION GC_ISO2( a0, b0, c0, d0, e0, f0, g0 ) RESULT( k )
    ! Used to compute the rate for these reactions:
    !    ISOP + OH = 0.3MCO3 + 0.3MGLY + 0.3CH2O
    !              + 0.15HPALD3 + 0.25HPALD1 + 0.4HO2
    !              + 0.6CO + 1.5OH + 0.3HPETHNL + LISOPOH
    !    ISOP + OH = 0.3CH2O + 0.15HPALD4 + 0.25HPALD2
    !              + 1.5OH + 0.9CO + 0.7HO2 + 0.3MGLY
    !              + 0.3ATOOH + LISOPOH
    !
    REAL(dp), INTENT(IN) :: a0, b0, c0, d0, e0, f0, g0
    REAL(dp)             :: k0, k1, k2, k
    !
    k0 = d0 * EXP( e0 / TEMP ) * EXP( 1.0E8_dp / TEMP**3 )
    k1 = f0 * EXP( g0 / TEMP )
    k2 = c0 * k0 / ( k0 + k1 )
    k  = a0 * EXP( b0 / TEMP ) * k2
  END FUNCTION GC_ISO2

  FUNCTION GC_EPO_a( a1, e1, m1 ) RESULT( k )
    ! Used to compute the rate for these reactions:
    !    RIPA   + OH = 0.67IEPOXA   + 0.33IEPOXB   + OH + 0.005LVOC
    !    RIPB   + OH = 0.68IEPOXA   + 0.321IEPOB   + OH + 0.005LVOC
    !    IEPOXA + OH = 0.67IEPOXA00 + 0.33IEPOXB00
    !    IEPOXB + OH = 0.81IEPOXA00 + 0.19IEPOXB00
    !    IHN2   + OH = 0.67IEPOXA   + 0.33IEPOXB   + NO2
    !    IHN3   + OH = 0.67IEPOXA   + 0.33IEPOXB   + NO2
    !    IHN1   + OH = IEPOXD       + NO2
    !    IHN4   + OH = IEPOXD       + NO2
    !    INPB   + OH = OH           + ITHN
    !    INPD   + OH = OH           + ITHN
    !    INPD   + OH = NO2          + ICHE
    !    ICN    + OH = NO2          + ICHE
    !
    REAL(dp), INTENT(IN) :: a1, e1, m1
    REAL(dp)             :: k1, k
    !
    k1 = 1.0_dp / ( m1 * NUMDEN + 1.0_dp )
    k  = a1 * EXP( e1 / TEMP ) *  K1
  END FUNCTION GC_EPO_a

  FUNCTION GC_PAN_abab( a0, b0, a1, b1, cf ) RESULT( k )
    ! Used to compute the rate for these reactions:
    !    MACR1OO + NO2 = MPAN
    !    MACRNO2 + NO2 = MPAN + NO2
    !
    ! For these reactions, these Arrhenius law terms evaluate to 1:
    !    EXP(b0/T)
    !    EXP(b1/T)
    ! because b0 = b1 = 0.  Therefore we can skip computing these
    ! terms.  This avoids excess CPU cycles. (bmy, 12/18/20)
    !
    ! Sept 27 2012: Added GC_PAN_abab per Kelvin Bates' requirements
    !               for aromatic chem.
    REAL(dp), INTENT(IN) :: a0, b0, a1, b1, cf
    REAL(dp)             :: k0, k1, kr, nc, f,  k
    !
    k0 = a0 * EXP( b0 / TEMP )
    k1 = a1 * EXP( b1 / TEMP )
    k0 = k0 * NUMDEN
    kr = k0 / k1
    nc = 0.75_dp - 1.27_dp * ( LOG10( cf ) )
    f  = 10.0_dp**( LOG10( cf ) / ( 1.0_dp + ( LOG10( kr ) / nc )**2 ) )
    k  = k0 * k1 * f / ( k0 + k1 )
  END FUNCTION GC_PAN_abab

  FUNCTION GC_PAN_acac( a0, c0, a1, c1, cf ) RESULT( k )
    ! Used to compute the rate for these reactions:
    !    MACR1OO + NO2 = MPAN
    !    MACRNO2 + NO2 = MPAN + NO2
    !
    ! For these reactions, these Arrhenius law terms evaluate to 1:
    !    EXP(b0/T)
    !    EXP(b1/T)
    ! because b0 = b1 = 0.  Therefore we can skip computing these
    ! terms.  This avoids excess CPU cycles. (bmy, 12/18/20)
    !
    REAL(dp), INTENT(IN) :: a0, c0, a1, c1, cf
    REAL(dp)             :: k0, k1, kr, nc, f,  k
    !
    k0 = a0 * TEMP_OVER_K300**c0
    k1 = a1 * TEMP_OVER_K300**c1
    k0 = k0 * NUMDEN
    kr = k0 / k1
    nc = 0.75_dp - 1.27_dp * ( LOG10( cf ) )
    f  = 10.0_dp**( LOG10( cf ) / ( 1.0_dp + ( LOG10( kr ) / nc )**2 ) )
    k  = k0 * k1 * f / ( k0 + k1 )
  END FUNCTION GC_PAN_acac

  FUNCTION GC_NIT( a0, b0, c0, n, x0, y0 ) RESULT( k )
    ! Used to compute the rate for these reactions:
    !    IHOO1    + NO = IHN2
    !    IHOO4    + NO = IHN4
    !    IHPOO1   + NO = IHTN
    !    IHPOO2   + NO = IHTN
    !    IHPOO2   + NO = IHTN
    !    IEPOXAOO + NO = IHTN
    !    IEPOXBOO + NO = IHTN
    !    IHCOO    + NO = IHTN
    !    ISOPNOO1 + NO = IDN
    !    ISOPNOO2 + NO = IDN
    !    IDHNDOO1 + NO = IDN
    !    IDHNDOO2 + NO = IDN
    !    INO2B    + NO = IDN
    !    INO2D    + NO = IDN
    !    IHPNBOO  + NO = IDN
    !    IHPNDOO  + NO = IDN
    !    MVK0HOO  + NO = 0.438MVKN
    !    MCROHOO  + NO = MCRHN
    !
    REAL(dp), INTENT(IN) :: a0, b0, c0, n,  x0, y0
    REAL(dp)             :: k0, k1, k2, k3, k4, k
    !
    k0 = 2.0E-22_dp * EXP( n )
    k1 = 4.3E-1_dp * ( TEMP / 298.0_dp )**(-8)
    k0 = k0 * NUMDEN
    k1 = k0 / k1
    k2 = ( k0 / ( 1.0_dp + k1 ) )                                            &
       * 4.1E-1_dp**( 1.0_dp / ( 1.0_dp + ( LOG10(k1) )**2) )
    k3 = k2 / ( k2 + c0 )
    k4 = A0 * ( x0 - TEMP*y0 )
    k  = k4 * EXP( b0 / TEMP ) * k3
    k  = MAX( k, 0.0_dp )
  END FUNCTION GC_NIT

  FUNCTION GC_ALK( a0, b0, c0, n, x0, y0 ) RESULT( k )
    ! Used to compute the rate for these reactions:
    !   IHOO1    + NO =      NO2 + ...
    !   IHOO4    + NO =      NO2 + ...
    !   IHP001   + NO =      NO2 + ...
    !   IHP002   + NO =      NO2 + ...
    !   IHP003   + NO =      NO2 + ...
    !   IEPOXAOO + NO =      NO2 + ...
    !   IEPOXBOO + NO =      NO2 + ...
    !   ICHOO    + NO =      NO2 + ...
    !   ISOPNOO1 + NO = 1.728NO2 + ...
    !   ISOPNOO2 + NO =      NO2 + ...
    !   IDHNDOO1 + NO =      NO2 + ...
    !   IDHNDOO2 + NO =      NO2 + ...
    !   IDHNBOO  + NO =      NO2 + ...
    !   IDHNDOO  + NO =      NO2 + ...
    !   INO2B    + NO = 2.000NO2 + ...
    !   INO2D    + NO =      NO2 + ...
    !   IHPNBOO  + NO = 1.065NO2 + ...
    !   IHPNDOO  + NO =      NO2 + ...
    !   MVKOHOO  + NO =      NO2 + ...
    !   MCROHOO  + NO =      NO2 + ...
    !
    REAL(dp), INTENT(IN) :: a0, b0, c0, n,  x0, y0
    REAL(dp)             :: k0, k1, k2, k3, k4, k
    !
    k0 = 2.0E-22_dp * EXP( n )
    k1 = 4.3E-1_dp * ( TEMP / 298.0_dp)**(-8)
    k0 = k0 * NUMDEN
    k1 = k0 / k1
    k2 = ( K0 / ( 1.0_dp +K1 ) )                                             &
       * 4.1E-1_dp**( 1.0_dp / ( 1.0_dp + ( LOG10( k1 ) )**2) )
    k3 = c0/ ( k2 + c0 )
    k4 = a0 * ( x0 - TEMP*y0 )
    k  = k4 * EXP( b0 / TEMP ) * k3
    k  = MAX( k, 0.0_dp )
  END FUNCTION GC_ALK

  FUNCTION GC_HO2HO2_acac( a0, c0, a1, c1 ) RESULT( k )
    ! Used to compute the rate for these reactions:
    !    HO2 + HO2 = H2O2 + O2
    !
    ! For this reaction, these Arrhenius law terms evaluate to 1:
    !    (300/T)**b0
    !    (300/T)**b1
    ! because b0 = b1 = 0.  Therefore we can skip computing these
    ! terms.  This avoids excess CPU cycles. (bmy, 12/18/20)
    !
    REAL(dp), INTENT(IN) :: a0, c0, a1, c1
    REAL(dp)             :: k0, k1, k
    !
    k0 = a0 * EXP( c0 / TEMP )
    k1 = a1 * EXP( c1 / TEMP )
    k  = ( k0     + k1         * NUMDEN                           )          &
       * ( 1.0_dp + 1.4E-21_dp * H2O    * EXP( 2200.0_dp / TEMP ) )
  END FUNCTION GC_HO2HO2_acac

  FUNCTION GC_TBRANCH_1_acac( a0, c0, a1, c1 ) RESULT( k )
    ! Temperature Dependent Branching Ratio, used for reactions:
    !    MO2 + MO2 = CH2O  + MOH + O2
    !    MO2 + MO2 = 2CH2O + 2HO2
    !
    ! For these reactions, these Arrhenius law terms evaluate to 1:
    !    (300/T)**b0
    !    (300/T)**b1
    ! because b0 = b1 = 0.  Therefore we can skip computing these
    ! terms.  This avoids excess CPU cycles. (bmy, 12/18/20)
    !
    REAL(dp), INTENT(IN) :: a0, c0, a1, c1
    REAL(dp)             :: k0, k1, k
    !
    k0 = a0 * EXP( c0 / TEMP )
    k1 = a1 * EXP( c1 / TEMP )
    k  = k0 / ( 1.0_dp + k1 )
  END FUNCTION GC_TBRANCH_1_acac

  FUNCTION GC_RO2HO2_aca( a0, c0, a1 ) RESULT( k )
    ! Carbon Dependence of RO2+HO2, used in these reactions:
    !    A3O2 + HO2 = RA3P
    !    PO2  + HO2 = PP
    !    KO2  + HO2 = 0.150OH + 0.150ALD2 + 0.150MCO3 + 0.850ATOOH
    !    B3O2 + HO2 = RB3P
    !    PRN1 + HO2 = PRPN
    !
    ! For these reactions, these Arrhenius law terms evaluate to 1:
    !    (300/T)**b0
    !    (300/T)**b1 * EXP(c1/T)
    ! Because b0 = b1 = c1 = 0.  Therefore we can skip computing these
    ! terms.  This avoids excess CPU cycles. (bmy, 12/18/20)
    !
    REAL(dp), INTENT(IN) :: a0, c0, a1
    REAL(dp)             :: k
    !
    k = a0 * EXP( c0 / TEMP )
    k = k * ( 1.0_dp - EXP( -0.245_dp * a1 ) )
  END FUNCTION GC_RO2HO2_aca

  FUNCTION GC_DMSOH_acac( a0, c0, a1, c1 ) RESULT( k )
    ! Reaction rate for:
    !    DMS + OH = 0.750SO2 + 0.250MSA + MO2
    !
    ! For this reaction, these Arrhenius law terms evaluate to 1:
    !    (300/T)**b0
    !    (300/T)**b1
    ! Because b0 = b1 = 0.  Therefore we can skip computing these
    ! terms.  This avoids excess CPU cycles. (bmy, 12/18/20)
    !
    REAL(dp), INTENT(IN) :: a0, c0, a1, c1
    REAL(dp)             :: k0, k1, k
    !
    k0 = a0 * EXP( c0 / TEMP )
    k1 = a1 * EXP( c1 / TEMP )
    k  = ( k0 * NUMDEN * 0.2095e0_dp ) / ( 1.0_dp + k1 * 0.2095e0_dp )
  END FUNCTION GC_DMSOH_acac

  FUNCTION GC_GLYXNO3_ac( a0, c0 ) RESULT( k )
    ! Reaction rate for:
    !    GLYX + NO3 = HNO3 + HO2 + 2CO
    !    i.e. the HO2 + 2*CO branch
    !
    ! For this reaction, this Arrhenius term evaluates to 1:
    !    (300/T)**b0
    ! because b0 = 0.  Therefore we can skip computing this
    ! term.  This avoids excess CPU cycles. (bmy, 12/18/20)
    !
    REAL(dp), INTENT(IN) :: a0, c0
    REAL(dp)             :: O2, k
    !
    ! ---  K = K1*([O2]+3.5D18)/(2*[O2]+3.5D18)
    O2 = NUMDEN * 0.2095_dp
    k  = a0 * EXP( c0 / TEMP )
    k   = k * ( O2 + 3.5E+18_dp ) / ( 2.0_dp * O2 + 3.5E+18_dp )
  END FUNCTION GC_GLYXNO3_ac

  FUNCTION GC_GLYCOH_A_a( a0 ) RESULT( k )
    ! Used to compute the rate for this reaction:
    !    GLYC + OH = 0.732CH2O + 0.361CO2  + 0.505CO    + 0.227OH
    !              + 0.773HO2  + 0.134GLYX + 0.134HCOOH
    ! which is the "A" branch of GLYC + OH.
    !
    ! For this reaction, these Arrhenius law terms evaluate to 1:
    !    (300/T)**b0 * EXP(c0/T)
    ! Because b0 = c0 = 0.  Therefore we can skip computing these
    ! terms.  This avoids excess CPU cycles. (bmy, 12/18/20)
    !
    REAL(dp), INTENT(IN) :: a0
    REAL(dp)             :: glyc_frac, k
    REAL(dp), PARAMETER  :: exp_arg = -1.0_dp / 73.0_dp
    !
    glyc_frac = 1.0_dp - 11.0729_dp * EXP( exp_arg * TEMP )
    glyc_frac = MAX( glyc_frac, 0.0_dp )
    k         = a0 * glyc_frac
  END FUNCTION GC_GLYCOH_A_a

  FUNCTION GC_GLYCOH_B_a( a0 ) RESULT( k )
    ! Used to compute the rate for this reaction:
    !    GLYC + OH = HCOOH + OH + CO
    ! which is the "B" branch of GLYC + OH.
    !
    ! For this reaction, these Arrhenius law terms evaluate to 1:
    !    (300/T)**b0 * EXP(c0/T)
    ! Because b0 = c0 = 0.  Therefore we can skip computing these
    ! terms.  This avoids excess CPU cycles. (bmy, 12/18/20)
    !
    REAL(dp), INTENT(IN) :: a0
    REAL(dp)             :: glyc_frac, k
    REAL(dp), PARAMETER  :: exp_arg = -1.0_dp / 73.0_dp
    !
    glyc_frac = 1.0_dp - 11.0729_dp * EXP( exp_arg * TEMP )
    glyc_frac = MAX( glyc_frac, 0.0_dp )
    k         = a0 * ( 1.0_dp - glyc_frac )
  END FUNCTION GC_GLYCOH_B_a

  FUNCTION GC_HACOH_A_ac( a0, c0 ) RESULT( k )
    ! Used to compute the rate for this reaction:
    !    HAC + OH = MGLY + HO2
    ! which is the "A" branch of HAC + OH.
    !
    ! For this reaction, this Arrhenius law term evaluates to 1:
    !    (300/T)**b0
    ! because b0 = 0.  Therefore we can skip computing this
    ! term.  This avoids excess CPU cycles. (bmy, 12/18/20)
    !
    REAL(dp), INTENT(IN) :: a0, c0
    REAL(dp)             :: k0, hac_frac, k
    REAL(dp), PARAMETER  :: exp_arg = -1.0_dp / 60.0_dp
    !
    k0       = a0 * EXP( c0 / TEMP )
    hac_frac = 1.0_dp - 23.7_dp * EXP( exp_arg * TEMP )
    hac_frac = MAX( hac_frac, 0.0_dp )
    k        = k0 * hac_frac
  END FUNCTION GC_HACOH_A_ac

  FUNCTION GC_HACOH_B_ac( a0, c0 ) RESULT( k )
    ! Used to compute the rate for this reaction:
    !    HAC + OH = 0.5HCOOH + OH + 0.5ACTA + 0.5CO2 + 0.5CO + 0.5MO2
    ! which is the "B" branch of HAC + OH.
    !
    ! For this reaction, this Arrhenius law term evaluates to 1:
    !    (300/T)**b0}
    ! because b0 = 0.  Therefore we can skip computing this
    ! term.  This avoids excess CPU cycles. (bmy, 12/18/20)
    !
    REAL(dp), INTENT(IN) :: a0, c0
    REAL(dp)             :: k0, hac_frac, k
    REAL(dp), PARAMETER  :: exp_arg = -1.0_dp / 60.0_dp
    !
    k0       = a0 * EXP( c0 / TEMP )
    hac_frac = 1.0_dp - 23.7_dp * EXP( exp_arg * TEMP )
    hac_frac = MAX( hac_frac, 0.0_dp )
    k        = k0 * ( 1.0_dp - hac_frac )
  END FUNCTION GC_HACOH_B_ac

  FUNCTION GC_RO2NO_A1_ac( a0, c0 ) RESULT( k )
    ! Reaction rate for the "A" branch of these RO2 + NO reactions:
    !    MO2  + NO = MENO3
    ! in which the "a1" parameter equals exactly 1.
    !
    ! For these reactions, these Arrhenius law terms evaluate to 1:
    !    (300/T)**b0
    !    (300/T)**b1 * EXP(c1/T)
    ! because b0 = b1 = c1 = 0.  Therefore we can skip computing
    ! these terms.  This avoids excess CPU cycles. (bmy, 1/4/20)
    !
    ! Special treatment for methyl nitrate based on observations
    ! as Carter and Atkinson formulation does not apply to C1.
    ! Value based on upper limit of Flocke et al. 1998 as applied
    ! in Fisher et al. 2018
    !
    REAL(dp), INTENT(IN) :: a0, c0
    REAL(dp)             :: k
    !
    k  = a0 * EXP( c0 / TEMP ) * 3.0e-4_dp
  END FUNCTION GC_RO2NO_A1_ac

  FUNCTION GC_RO2NO_B1_ac( a0, c0 ) RESULT( k )
    ! Reaction rate for the "B" branch of these RO2 + NO reactions:
    !    MO2 + NO = CH2O + NO2 + HO2
    ! in which the "a1" parameter equals exactly 1.
    !
    ! For these reactions, these Arrhenius law terms evaluate to 1:
    !    (300/T)**b0
    !    (300/T)**b1 * EXP(c1/T)
    ! because b0 = c0 = c1 = 0.  Therefore we can skip computing
    ! these terms.  This avoids excess CPU cycles. (bmy, 1/4/20)
    !
    REAL(dp), INTENT(IN) :: a0, c0
    REAL(dp), PARAMETER  :: one_minus_fyrno3 = 1.0_dp - 3.0e-4_dp
    REAL(dp)             :: k
    !
    k = a0 * EXP( c0 / TEMP ) * one_minus_fyrno3
  END FUNCTION GC_RO2NO_B1_ac

  FUNCTION GC_RO2NO_A2_aca( a0, c0, a1 ) RESULT( k )
    ! Reaction rate for the "A" branch of these RO2 + NO reactions,
    !    ETO2 + NO = ETNO3
    !    A3O2 + NO = NPRNO3
    !    R4O2 + NO = R4N2
    !    B3O2 + NO = IPRNO3
    ! in which the "a1" parameter is greater than 1.0.
    !
    ! For these reactions, these Arrhenius law terms evaluate to 1:
    !    (300/T)**b0
    !    (300/T)**b1 * EXP(c1/T)
    ! because b0 = b1 = c1 = 0.  Therefore we can skip computing
    ! these terms.  This avoids excess CPU cycles. (bmy, 1/4/20)
    !
    REAL(dp), INTENT(IN) :: a0,  c0,   a1
    REAL(dp)             :: k0,  k, yyyn, xxyn
    REAL(dp)             :: aaa, rarb, zzyn, fyrno3
    !
    k0     = a0 * EXP( c0 / TEMP )
    xxyn   = 1.94e-22_dp * EXP( 0.97_dp * a1 ) * NUMDEN
    yyyn   = 0.826_dp * ( ( 300.0_dp / TEMP )**8.1_dp )
    aaa    = LOG10( xxyn / yyyn )
    zzyn   = ( 1.0_dp / ( 1.0_dp + ( aaa *  aaa  ) ) )
    rarb   = ( xxyn   / ( 1.0_dp + ( xxyn / yyyn ) ) ) * ( 0.411_dp**zzyn )
    fyrno3 = ( rarb   / ( 1.0_dp +   rarb          ) )
    k      = k0 * fyrno3
  END FUNCTION GC_RO2NO_A2_aca

  FUNCTION GC_RO2NO_B2_aca( a0, c0, a1 ) RESULT( k )
    ! Reaction rate for the "B" branch of these RO2 + NO reactions:
    !    ETO2 + NO = NO2 +     HO2 + ...
    !    A3O2 + NO = NO2 +     HO2 + ...
    !    R4O2 + NO = NO2 + 0.27HO2 + ...
    !    B3O2 + NO = NO2 +     HO2 + ...
    ! in which the "a1" parameter is greater than 1.0.
    !
    ! For these reactions, these Arrhenius law terms evaluate to 1:
    !    (300/T)**b0
    !    (300/T)**b1 * EXP(c1/T)
    ! because b0 = c0 = c1 = 0.  Therefore we can skip computing
    ! these terms.  This avoids excess CPU cycles. (bmy, 1/4/20)
    !
    ! Use this function when a1 input argument is greater than 1.0.
    ! This avoids IF statements, which saves CPU cycles (bmy, 1/4/20)
    !
    REAL(dp), INTENT(IN) :: a0,  c0,   a1
    REAL(dp)             :: k0,  k, yyyn, xxyn
    REAL(dp)             :: aaa, rarb, zzyn, fyrno3
    !
    k0     = a0 * EXP( c0 / TEMP )
    xxyn   = 1.94e-22_dp * EXP(  0.97_dp * a1 ) * NUMDEN
    yyyn   = 0.826_dp * ( K300_OVER_TEMP**8.1_dp )
    aaa    = LOG10( xxyn / yyyn )
    zzyn   = ( 1.0_dp / ( 1.0_dp + ( aaa  * aaa  ) ) )
    rarb   = ( xxyn   / ( 1.0_dp + ( xxyn / yyyn ) ) ) * ( 0.411_dp**zzyn )
    fyrno3 = ( rarb   / ( 1.0_dp +   rarb          ) )
    k      = k0 * ( 1.0_dp - fyrno3 )
  END FUNCTION GC_RO2NO_B2_aca

  FUNCTION GCJPLEQ_acabab( a0, c0, a1, b1, a2, b2, fv ) RESULT( k )
    ! Calculates the equilibrium constant
    ! Find the backwards reaction by K=kforward/kbackwards
    ! Calculates the rate constant of the forward reaction
    !
    ! Used to compute the rate for these reactions:
    !    PPN        = RCO3 + NO2
    !    PAN        = MCO3 + NO2
    !    ClOO  {+M} = Cl   + O2 {+M}
    !    Cl2O2 {+M} = 2ClO      {+M}
    !
    ! For these reactions, these Arrhenius law terms evaluate to 1:
    !    (300/T)**b0
    !    EXP(c1/T)
    !    EXP(c2/T)
    ! because b0 = c1 = c2 = 0.  Therefore we can skip computing these terms.
    ! Also, fct1 = fct2 = 0, so we will skip those terms as well.  This is
    ! more computationally efficient. (bmy, 1/25/20)
    !
    REAL(dp), INTENT(IN) :: a0, c0, a1, b1, a2, b2, fv
    REAL(dp)             :: k0, k1, k
    !
    k0 = a0 * EXP( c0 / TEMP )               ! backwards rxn rate
    k1 = GCJPLPR_abab( a1, b1, a2, b2, fv )  ! forwards rxn rate
    k  = k1 / k0
  END FUNCTION GCJPLEQ_acabab

  FUNCTION GCJPLPR_aa( a1, a2, fv ) RESULT( k )
    ! Third body effect for pressure dependence of rate coefficients.
    ! a1 is Arrhenius parameters for the lower-limit rate.
    ! a2 is Arrhenius parameters for the upper-limit rate.
    ! fv is the falloff curve paramter, (see ATKINSON ET. AL (1992)
    ! J. Phys. Chem. Ref. Data 21, P. 1145). Usually fv = 0.6.
    !
    ! Used to compute the rate for this reaction:
    !    Cl + PRPE {+M} = HCl + PO2 {+M}
    !
    ! For this reactions, these Arrhenius law terms evaluate to 1:
    !    (300/T)**b1 * EXP(c1/T)
    !    (300/T)**b2 * EXP(c2/T)
    ! because b1 = b2 = c1 = c2 = 0.  Therefore we can skip computing
    ! these terms.  Also, fct1 = fct2 = 0, so we will skip computing
    ! these terms as well.  This is more computationally efficient.
    ! (bmy, 1/25/20)
    !
    REAL(dp), INTENT(IN) :: a1,   a2,    fv
    REAL(dp)             :: rlow, xyrat, blog, fexp, k
    !
    rlow  = a1 * NUMDEN
    xyrat = rlow / a2         ! rhigh = a2
    blog  = LOG10( xyrat )
    fexp  = 1.0_dp / ( 1.0_dp + ( blog * blog ) )
    k     = rlow * ( fv**fexp ) / ( 1.0_dp + xyrat )
  END FUNCTION GCJPLPR_aa

  FUNCTION GCJPLPR_aba( a1, b1, a2, fv ) RESULT( k )
    ! Third body effect for pressure dependence of rate coefficients.
    ! a1, b1 are the Arrhenius parameters for the lower-limit rate.
    ! a2     is  the Arrhenius parameters for the upper-limit rate.
    ! fv     is the falloff curve paramter, (see ATKINSON ET. AL (1992)
    !        J. Phys. Chem. Ref. Data 21, P. 1145). Usually fv = 0.6.
    !
    ! Used to compute the rate for these reactions:
    !    OH  + OH  {+M} = H2O2
    !    NO2 + OH  {+M} = HNO3       {+M}
    !    Cl  + O2  {+M} = ClOO       {+M}
    !    SO2 + OH  {+M} = SO4  + HO2
    !    Br  + NO2 {+M} = BrNO2      {+M}
    !    NO  + O   {+M} = NO2        {+M}
    !    I   + NO2 {+M} = IONO       {+M}
    !    I   + NO  {+M} = INO        {+M}
    !
    ! For these reactions, these Arrhenius law terms evaluate to 1:
    !    EXP(c1/T)
    !    (300/T)**b2 * EXP(c2/T)
    ! because b2 = c1 = c2 = 0.  Therefore we can skip computing these
    ! terms.  Also, fct1 = fct2 = 0, so we will skip computing these
    ! terms as well.  This is more computationally efficient.
    ! (bmy, 1/25/20)
    !
    REAL(dp), INTENT(IN) :: a1,   b1,    a2,   fv
    REAL(dp)             :: rlow, xyrat, blog, fexp, k
    !
    rlow  = a1 * ( K300_OVER_TEMP**b1 ) * NUMDEN
    xyrat = rlow / a2                                  ! rhigh = a2
    blog  = LOG10( xyrat )
    fexp  = 1.0_dp / ( 1.0_dp + ( blog * blog ) )
    k     = rlow * ( fv**fexp ) / ( 1.0_dp + xyrat )
  END FUNCTION GCJPLPR_aba

  FUNCTION GCJPLPR_abab( a1, b1, a2, b2, fv ) RESULT( k )
    ! Third body effect for pressure dependence of rate coefficients.
    ! a1, b1 are the Arrhenius parameters for the lower-limit rate.
    ! a2, b2 are the Arrhenius parameters for the upper-limit rate.
    ! fv     is the falloff curve paramter, (see ATKINSON ET. AL (1992)
    !        J. Phys. Chem. Ref. Data 21, P. 1145). Usually fv = 0.6.
    !
    ! Used to compute the rate for these reactions:
    !    NO   + OH  {+M} = HNO2  {+M}
    !    HO2  + NO2 {+M} = HNO4
    !    NO2  + NO3 {+M} = N2O5
    !    ClO  + NO2 {+M} = ClNO3 {+M}
    !    MCO3 + NO2 {+M} = PAN
    !    RCO3 + NO2 {+M} = PPN
    !    PRPE + OH  {+M} = PO2
    !    MO2  + NO2 {+M} = MPN   {+M}
    !    BrO  + NO2 {+M} = BrNO3 {+M}
    !    NO2  + O   {+M} = NO3   {+M}
    !    H    + O2  {+M} = HO2   {+M}
    !    IO   + NO2 {+M} = IONO2 {+M}
    !
    ! For these reactions, these Arrhenius law terms evaluate to 1:
    !    EXP(c1/T)
    !    EXP(c2/T)
    ! because c1 = c2 = 0.  Therefore we can skip computing these
    ! terms.  Also, fct1 = fct2 = 0, so we will skip computing these
    ! terms as well.  This is more computationally efficient.
    ! (bmy, 1/25/20)
    !
    REAL(dp), INTENT(IN) :: a1,   b1,    a2,    b2,   fv
    REAL(dp)             :: rlow, rhigh, xyrat, blog, fexp, k
    !
    rlow  = a1 * ( K300_OVER_TEMP**b1 ) * NUMDEN
    rhigh = a2 * ( K300_OVER_TEMP**b2 )
    xyrat = rlow / rhigh
    blog  = LOG10( xyrat )
    fexp  = 1.0_dp / ( 1.0_dp + ( blog * blog ) )
    k     = rlow * ( fv**fexp ) / ( 1.0_dp + xyrat )
  END FUNCTION GCJPLPR_abab

  FUNCTION GCJPLPR_abcabc( a1, b1, c1, a2, b2, c2, fv ) RESULT( k )
    ! Third body effect for pressure dependence of rate coefficients.
    ! a1, b1, c1 are the Arrhenius parameters for the lower-limit rate.
    ! a2, b2, c2 are the Arrhenius parameters for the upper-limit rate.
    ! fv         is the falloff curve paramter, (see ATKINSON ET. AL (1992)
    !           J. Phys. Chem. Ref. Data 21, P. 1145). Usually fv = 0.6.
    !
    ! Used to compute the rate for these reactions:
    !    HNO4 {+M} = HO2 + NO2
    !    N2O5 {+M} = NO2 + NO3
    !    MPN  {+M} = MO2 + NO2
    !
    REAL(dp), INTENT(IN) :: a1,   b1,    c1,    a2,   b2,   c2,  fv
    REAL(dp)             :: rlow, rhigh, xyrat, blog, fexp, k
    !
    rlow  = a1 * ( K300_OVER_TEMP**b1 ) * EXP( c1 / TEMP ) * NUMDEN
    rhigh = a2 * ( K300_OVER_TEMP**b2 ) * EXP( c2 / TEMP )
    xyrat = rlow / rhigh
    blog  = LOG10( xyrat )
    fexp  = 1.0_dp / ( 1.0_dp + ( blog * blog ) )
    k     = rlow * ( fv**fexp ) / ( 1.0_dp + xyrat )
  END FUNCTION GCJPLPR_abcabc

  FUNCTION GCJPLAC_ababac( a1, b1, a2, b2, a3, c3, fv ) RESULT( k )
    ! Rate coefficient for activation reactions competing with a 
    ! termolecular association pathway
    ! a1, b1 are the Arrhenius parameters for the lower-limit rate.
    ! a2, b2 are the Arrhenius parameters for the upper-limit rate.
    ! a3, c3 are Arrhenius parameters for the activation path
    ! fv     is the falloff curve parameter, usually = 0.6.
    !
    ! Used to compute the rate for these reactions:
    !    NO2  + O  = O2 + NO
    !    HNO3 + OH = NO3 + H2O
    !    CO   + OH = HO2 + CO2
    !
    REAL(dp), INTENT(IN) :: a1, b1, a2, b2, a3, c3, fv
    REAL(dp)             :: rlow, rhigh, xyrat, blog
    REAL(dp)             :: fexp, k1, k2, k
    !
    rlow  = a1 * ( K300_OVER_TEMP**b1 ) * NUMDEN
    rhigh = a2 * ( K300_OVER_TEMP**b2 )
    xyrat = rlow / rhigh
    blog  = LOG10( xyrat )
    fexp  = 1.0_dp / ( 1.0_dp + ( blog * blog ) )
    k1    = rlow * ( fv**fexp ) / ( 1.0_dp + xyrat )
    k2    = a3 * EXP( c3 / TEMP )
    k     = k2 * (1.0_dp - (k1 / rhigh) )
  END FUNCTION GCJPLAC_ababac
  
  !#########################################################################
  !#####        RATE-LAW FUNCTIONS FOR HETEROGENEOUS REACTIONS         #####
  !#####   Some common functions are defined in rateLawUtilFuncs.F90   #####
  !#########################################################################

  !=========================================================================
  ! Hetchem rate-law functions for BrNO3
  !=========================================================================
  SUBROUTINE Gam_BrNO3_Aer( H, C_Br, C_Cl, C_I, gamma, branchBr, branchCl, branchI, branchH2O )

    !
    ! Calculates reactive uptake coefficients [1] for BrNO3 + Br-,BrNO3 + Cl-,BrNO3 + I-
    ! and BrNO3 + H2O.
    ! Adding Cl- did not increase the rate beyond BrNO3 + H2O,
    ! so this isn't calculated separately [Dieber et al., 2004] [old note]
    ! [ARM] branch halogens separately
    TYPE(HetState), INTENT(IN) :: H
    REAL(dp), INTENT(IN)       :: C_Br     ! Br concentration (mol/L)
    REAL(dp), INTENT(IN)       :: C_Cl     ! Cl concentration (mol/L)[ARM]
    REAL(dp), INTENT(IN)       :: C_I      ! I concentration (mol/L) [ARM]
    REAL(dp), INTENT(OUT)      :: gamma    ! Rxn prob [1]
    REAL(dp), INTENT(OUT)      :: branchBr ! BrNO3 + HBr- branch ratio [1]
    REAL(dp), INTENT(OUT)      :: branchCl ! BrNO3 + HCl- branch ratio [ARM]
    REAL(dp), INTENT(OUT)      :: branchI  ! BrNO3 + HI- branch ratio [ARM]
    REAL(dp), INTENT(OUT)      :: branchH2O  ! BrNO3 + H2O- branch ratio [ARM]
    !
    ! 1 / mass accum coeff
    REAL(dp), PARAMETER :: INV_AB = 1.0_dp / 0.063_dp   ! 1 / mass accum coeff
    ! H2k0 where H=henry's law constant and k0 = first-order rate
    ! constant for uptake of BrNO3 in H2O
    ! The product of H and sqrt(k0) is experimentally determined (see IUPAC)
    REAL(dp), PARAMETER :: K_0    = 1.2e+5_dp ** 2.0_dp !K_0 is Cl and H2O combined rate Deiber et al 2004
    ! Aqueous phase diffusion coefficient
    REAL(dp), PARAMETER :: D_l    = 5.0e-6_dp           ! Deiber et al 2004
    !
    REAL(dp) :: M_X, cavg, k_Br, k_I, k_tot, gb0, gb2, gb_tot !gbr
    !
    ! thermal velocity (cm/s)
    M_X      = MW(ind_BrNO3) * 1.0e-3_dp
    cavg     = SQRT( EIGHT_RSTARG_T / ( H%PI * M_X ) ) * 100.0_dp
    !
    ! H2k2br cm2 s-1. H=henry's law constant, k2 = second order rate
    ! constant for ClNO3+Br
    ! This is similar to K_0 above. k0 = k2 * [Br-]
    k_Br     = 1.0e+12_dp * C_Br
    k_I      = 1.0e+12_dp * C_I ![ARM] same as bromine
    !
    ! Calculate gb1 for BrNO3 + Cl-
    ! Following [Deiber et al., 2004], gamma is not significantly different
    ! from BrNO3 + H2O (gamma = 0.0244) independent of Cl- concentration,
    ! but BrCl rather than HOBr formed. gb2 can be calculated reversely from
    ! gb1 = gb0 hydrolysis 
    gb0      = FOUR_R_T * 1.2e+5_dp * SQRT( D_l ) / cavg
    ! k_tot is the first order rate constant for the sum of BrNO3+H2O and BrNO3+Br-
    k_tot    = K_0 + k_Br  + k_I ![ARM] K_0 is Cl and H2O combined rate Deiber et al 2004
! Prevent div by zero [ARM, added if statement]
    gamma    = 0.0_dp
    branchCl = 0.0_dp
    branchBr = 0.0_dp
    branchI  = 0.0_dp
    branchH2O  = 0.0_dp
    IF ( k_tot > 0.0_dp ) THEN    

    	gb_tot   = FOUR_R_T * SQRT( k_tot * D_l ) / cavg
    	!
    	! Reaction probability for BrNO3 + Br- [1]
    	gamma    = 1.0_dp / ( INV_AB + 1.0_dp / gb_tot )
    	!
    	! Branching ratio for ClNO3 + HBr-
    	! NOTE: ClNO3 + Cl was 1 - branchBr but now we calculate it separately
    	branchBr = k_Br / k_tot
    	branchCl = 0.5_dp * K_0  / k_tot !assume k0 = total rate for water and HCl and products are split half and half 
    	branchI  = k_I / k_tot
    	branchH2O  = branchCl
    ENDIF        
  END SUBROUTINE Gam_BrNO3_Aer

  SUBROUTINE Gam_BrNO3_Ice( H, gamma, brHCl, brHBr, brH2O )
    !
    ! Computes the reactive uptake probability and branching ratio
    ! for BrNO3 + H2O, ClNO3 + HCl, and ClNO3 + HBr in ice clouds
    !
    TYPE(HetState), INTENT(IN)  :: H             ! Hetchem State
    REAL(dp),       INTENT(OUT) :: gamma         ! Uptake prob [1]
    REAL(dp),       INTENT(OUT) :: brHCl         ! BrNO3 + HCl branch ratio
    REAL(dp),       INTENT(OUT) :: brHBr         ! BrNO3 + HBr branch ratio
    REAL(dp),       INTENT(OUT) :: brH2O         ! BrNO3 + H2O branch ratio
    !
    !
    REAL(dp) :: g1, g2, g3
    !
    ! BrNO3 + HCl uptake probability [1] (Crowley et al., 2010)
    g1    = 0.3_dp * H%HCl_theta
    !
    ! BrNO3 + HBr uptake probability [1] (Crowley et al., 2010)
    g2    = 6.6e-3_dp * EXP( 700.0_dp / TEMP ) * H%HBr_theta
    !
    ! BrNO3 + H2O uptake probability [1] (Crowley et al., 2010)
    g3    = 5.3e-4_dp * EXP( 1100.0_dp / TEMP )
    !
    ! Total reaction probability
    gamma = g1 + g2 + g3
    !
    ! Branching ratios for each path (HCl, HBr, H2O)
    brHCl = g1 / gamma
    brHBr = g2 / gamma
    brH2O = g3 / gamma
  END SUBROUTINE Gam_BrNO3_Ice

  FUNCTION BrNO3uptkByH2O( H ) RESULT( k )
    !
    ! Computes the uptake rate [1/s] for BrNO3 + H2O  (cf. Johan Schmidt)
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
    !
!    REAL(dp) :: gamma, gamLiq, gamIce, srMW      ! local vars
    REAL(dp) :: gamma, gammaIce, srMW      ! local vars
    REAL(dp) :: area,       branchH2O, branchLiq
    REAL(dp) :: dummy1, dummy2, dummy3
    REAL(dp) :: branchIce,  dum1,     dum2

    !
    k      = 0.0_dp
!    gamLiq = 0.0021_dp * TEMP - 0.561_dp         ! Rxn prob, liq (Deiber 2004)
!    gamIce = 5.3e-4_dp * EXP( 1100.0_dp / TEMP ) ! Rxn prob on ice
    srMw   = SR_MW(ind_BrNO3)

    ! Rxn rate of BrNO3 + H2O on fine sea salt in clear sky
       CALL Gam_BrNO3_Aer(                                          &
            H, H%Br_conc_SSA, H%Cl_conc_SSA, H%I_conc_SSA,          &
            gamma, dummy1, dummy2, dummy3,  branchH2O              )
    area      = H%ClearFr * H%aClArea
    branchLiq = branchH2O
    k         = k + Ars_L1K( area, H%aClRadi, gamma, srMw ) * branchLiq

    !
    ! BrNO3 + H2O on sulfate and sea salt (clear sky)
!    gamma = gamLiq
!    k = k + Ars_L1K( H%ClearFr * H%xArea(SUL), H%xRadi(SUL), gamma, srMw )
!    k = k + Ars_L1K( H%ClearFr * H%xArea(SSA), H%xRadi(SSA), gamma, srMw )
!    k = k + Ars_L1K( H%ClearFr * H%xArea(SSC), H%xRadi(SSC), gamma, srMw )
!    k = k + H%xArea(SLA) * H%KHETI_SLA(BrNO3_plus_H2O)
    !
    ! BrNO3 + H2O uptake on irregular ice cloud (clear sky)
    gamma = 0.3_dp                              ! rxn prob, ice [1]
    IF ( H%NatSurface ) gamma = 0.001_dp        ! rxn prob, NAT [1]
    k = k + Ars_L1K( H%ClearFr * H%xArea(IIC), H%xRadi(IIC), gamma, srMw )

    IF ( .not. H%stratBox ) THEN
    !
    ! BrNO3 + H2O in tropospheric cloud
!    k = k + CloudHet( H, srMw, gamLiq, gamIce, 1.0_dp, 1.0_dp )
       CALL Gam_BrNO3_Aer(                                          &
          H, H%Br_conc_Cld, H%Cl_conc_Cld, H%I_conc_Cld,            &
          gamma, dummy1, dummy2, dummy3, branchH2O              )

       branchLiq = branchH2O

      ! ClNO3 + H2O uptake prob [1] in tropospheric ice cloud
       CALL Gam_BrNO3_Ice( H, gammaIce, dum1, dum2, branchIce )

       ! BrNO3 + H2O rxn rate in cloudy tropopsheric grid box
       k = k + CloudHet( H, srMw, gamma, gammaIce, branchLiq, branchIce )

    ENDIF
    !
    ! Assume BrNO3 is limiting, so update the removal rate accordingly
    k = kIIR1Ltd( C(ind_BrNO3), C(ind_H2O), k )
  END FUNCTION BrNO3uptkByH2O

  FUNCTION BrNO3uptkByHCl( H ) RESULT( k )
    !
    ! Computes uptake rate for BrNO3(g) + HCl(l,s)
    ! in polar stratospheric clouds and on tropospheric sulfate.
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn prob[1], rxn rate [1/s]
    REAL(dp)                   :: srMw           ! local vars
    REAL(dp)                   :: gammaIce, branchIce, dum1, dum2
    REAL(dp)                   :: dummy1, dummy2, dummy3
    REAL(dp)                   :: gamma, branchLiq, branchCl
    !
    k    = 0.0_dp
    srMw = SR_MW(ind_BrNO3)
    !
    ! Apply BrNO3 uptake in stratosphere
    ! NOTE: NAT and ICE both use the same gamma = 0.3
    IF ( H %stratBox ) THEN
       k = k + Ars_L1K( H%xArea(SUL), H%xRadi(SUL), 0.9_dp, srMw )
       k = k + H%xArea(SLA) * H%KHETI_SLA(BrNO3_plus_HCl)
       k = k + Ars_L1K( H%xArea(IIC), H%xRadi(IIC), 0.3_dp, srMw )
    ELSE

       ! BrNO3 + HCl uptake rate in tropospheric liquid cloud
       CALL Gam_BrNO3_Aer(                                      &
            H, H%Br_conc_Cld, H%Cl_conc_Cld, H%I_conc_Cld,      &
            gamma, dummy1, dummy2, dummy3, branchCl             )


       ! BrNO3 + HCl uptake rate in tropospheric ice cloud
       CALL Gam_BrNO3_Ice( H, gammaIce, branchIce, dum1, dum2 )
!       k = k + CloudHet( H, srMw, 0.0_dp, gammaIce, 0.0_dp, branchIce )
       k = k + CloudHet( H, srMw, gamma, gammaIce, branchLiq, branchIce )
    ENDIF

    ! Assume BrNO3 is limiting, so update the removal rate accordingly
    k = kIIR1Ltd( C(ind_BrNO3), C(ind_HCl), k )

    ! Force to zero if HetRate flag is turned on
    IF ( H%TurnOffHetRates ) k = 0.0_dp

  END FUNCTION BrNO3uptkByHCl

  FUNCTION BrNO3uptkByHBr( H ) RESULT( k )
    !
    ! Computes the reaction rate [1/s] of BrNO3(g) + HBr-.
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! Rxn rate [1/s]
    !
    REAL(dp) :: branchBr, branchLiq, branchIce, dum1
    REAL(dp) :: dum2,     gamma,     gammaIce,  srMw
    REAL(dp)                   :: dummy1, dummy2, dummy3

    !
    k    = 0.0_dp
    srMw = SR_MW(ind_BrNO3)
    !
    IF ( .not. H%stratBox ) THEN
       !
       ! BrNO3 + HBr uptake rate in tropospheric liquid cloud
       CALL Gam_BrNO3_Aer(                                          &
            H, H%Br_conc_Cld, H%Cl_conc_Cld, H%I_conc_Cld,          &
            gamma, dummy1, dummy2, dummy3, branchBr              )
       branchLiq = branchBr * H%frac_Br_CldG
       !
       ! no BrNO3 + HBr uptake rate in tropospheric ice cloud
       ! Note that this does happen for ClNO3 so may add later
!       gammaIce  = 0.0_dp
!       branchIce = 0.0_dp
       ! BrNO3 + HBr uptake rate in tropospheric ice cloud
       CALL Gam_BrNO3_Ice( H, gammaIce, dum1, branchIce, dum2 )

       ! ClNO3 + HBr overall uptake rate, accounting for cloud fraction
       k = CloudHet( H, srMw, gamma, gammaIce, branchLiq, branchIce )
    ENDIF
    !
    ! Assume ClNO3 is limiting, so recompute reaction rate accordingly
    k = kIIR1Ltd( C(ind_BrNO3), C(ind_HBr), k )
  END FUNCTION BrNO3uptkByHBr



  FUNCTION BrNO3uptkByHI( H ) RESULT( k )
    !
    ! Computes the reaction rate [1/s] of BrNO3(g) + HI-.  [ARM]
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! Rxn rate [1/s]
    !
    REAL(dp) :: branchI, branchLiq, branchIce, dum1
    REAL(dp) :: dum2,     gamma,     gammaIce,  srMw
    REAL(dp) :: dummy1, dummy2, dummy3
    !
    k    = 0.0_dp
    srMw = SR_MW(ind_BrNO3)
    !
    IF ( .not. H%stratBox ) THEN
       !
       ! BrNO3 + HI uptake rate in tropospheric liquid cloud
       CALL Gam_BrNO3_Aer(                                    &
            H, H%Br_conc_Cld, H%Cl_conc_Cld, H%I_conc_Cld,    &
           gamma, dummy1, dummy2, dummy3, branchI             )
       branchLiq = branchI * H%frac_I_CldG
       !
       ! no BrNO3 + HI uptake rate in tropospheric ice cloud
       ! Note that this does happen for ClNO3 so may add later
!       gammaIce  = 0.0_dp
!       branchIce = 0.0_dp
       ! BrNO3 + HI uptake rate in tropospheric ice cloud
       CALL Gam_BrNO3_Ice( H, gammaIce, dum1, branchIce, dum2 )

       ! ClNO3 + HI overall uptake rate, accounting for cloud fraction
       k = CloudHet( H, srMw, gamma, gammaIce, branchLiq, branchIce )
    ENDIF
    !
    ! Assume BrNO3 is limiting, so recompute reaction rate accordingly
    k = kIIR1Ltd( C(ind_BrNO3), C(ind_HI), k )
  END FUNCTION BrNO3uptkByHI



  FUNCTION BrNO3uptkByBrSALA( H ) RESULT( k )
    !
    ! Computes rxn rate [1/s] of BrNO3 + BrSALA.
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! Rxn rate [1/s]
    !
    REAL(dp) :: area, branch, branchBr, gamma, srMw
    REAL(dp) :: dummy1, dummy2, dummy3
    !
    k    = 0.0_dp
    srMw = SR_MW(ind_BrNO3)
    !
    ! First compute uptake of BrNO3 + BrSALA in tropospheric cloud
    IF ( .not. H%stratBox ) THEN
       !
       ! Compute BrNO3 + BrSALA uptake rate & branching ratio
       CALL Gam_BrNO3_Aer(                                      &
            H, H%Br_conc_Cld, H%Cl_conc_Cld, H%I_conc_Cld,      &
            gamma, dummy1, dummy2, dummy3, branchBr             )
       branch = branchBr * H%frac_Br_CldA
       !
       ! Compute BrNO3 + BrSALA uptake rate accounting for cloud fraction
       k = k + CloudHet( H, srMw, gamma, 0.0_dp, branch, 0.0_dp )
    ENDIF
    !
    ! Compute uptake rate of BrNO3 + BrSALA in clear sky
    CALL Gam_BrNO3_Aer(                                      &
         H, H%Br_conc_SSA, H%Cl_conc_SSA, H%I_conc_SSA,      &
         gamma, dummy1, dummy2, dummy3,  branchBr            )
    area = H%ClearFr * H%aClArea
    k    = k + Ars_L1K( area, H%aClRadi, gamma, srMw ) * branchBr
    !
    ! Assume BrNO3 is limiting, so recompute reaction rate accordingly
    k = kIIR1Ltd( C(ind_BrNO3), C(ind_BrSALA), k )
  END FUNCTION BrNO3uptkByBrSALA

  FUNCTION BrNO3uptkByBrSALC( H ) RESULT( k )
    !
    ! Computes rxn rate [1/s] of BrNO3 + BrSALC.
    !
    TYPE(HetState), INTENT(IN) :: H
    REAL(dp)                   :: k
    !
    REAL(dp) :: area, branch, branchBr, gamma, srMw
    REAL(dp) :: dummy1, dummy2, dummy3
    !
    k    = 0.0_dp
    srMw = SR_MW(ind_BrNO3)
    !
    ! First compute uptake of BrNO3 + BrSALA in tropospheric cloud
    IF ( .not. H%stratBox ) THEN
       !
       ! Compute BrNO3 + BrSALA uptake rate & branching ratio
       CALL Gam_BrNO3_Aer(                                      &
            H, H%Br_conc_Cld, H%Cl_conc_Cld, H%I_conc_Cld,      &
            gamma, dummy1, dummy2, dummy3, branchBr             )
       branch = branchBr * H%frac_Br_CldC
       !
       ! Compute BrNO3 + BrSALC uptake rate accounting for cloud fraction
       k = k + CloudHet( H, srMw, gamma, 0.0_dp, branch, 0.0_dp )
    ENDIF
    !
    ! Compute uptake rate of BrNO3 + BrSALA in clear sky
    CALL Gam_BrNO3_Aer(                                      &
         H, H%Br_conc_SSA, H%Cl_conc_SSA, H%I_conc_SSA,      &
         gamma, dummy1, dummy2, dummy3,  branchBr            )
    area = H%ClearFr * H%xArea(SSC)
    k    = k + Ars_L1K( area, H%xRadi(SSC), gamma, srMw ) * branchBr
    !
    ! Assume ClNO3 is limiting, so recompute reaction rate accordingly
    k = kIIR1Ltd( C(ind_BrNO3), C(ind_BrSALC), k )
  END FUNCTION BrNO3uptkByBrSALC






  FUNCTION BrNO3uptkBySALACL( H ) RESULT( k )
    !
    ! Computes rxn rate [1/s] of BrNO3 + SALACL.
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! Rxn rate [1/s]
    !
    REAL(dp) :: area, branch, branchCl, gamma, srMw
    REAL(dp) :: dummy1, dummy2, dummy3
    !
    k    = 0.0_dp
    srMw = SR_MW(ind_BrNO3)
    !
    ! First compute uptake of BrNO3 + SALACL in tropospheric cloud
    IF ( .not. H%stratBox ) THEN
       !
       ! Compute BrNO3 + SALACL uptake rate & branching ratio
       CALL Gam_BrNO3_Aer(                                      &
            H, H%Br_conc_Cld, H%Cl_conc_Cld, H%I_conc_Cld,      &
            gamma, dummy1, dummy2, dummy3, branchCl             )
       branch = branchCl * H%frac_Cl_CldA
       !
       ! Compute BrNO3 + SALACL uptake rate accounting for cloud fraction
       k = k + CloudHet( H, srMw, gamma, 0.0_dp, branch, 0.0_dp )
    ENDIF
    !
    ! Compute uptake rate of BrNO3 + SALACL in clear sky
    CALL Gam_BrNO3_Aer(                                      &
         H, H%Br_conc_SSA, H%Cl_conc_SSA, H%I_conc_SSA,      &
         gamma, dummy1, dummy2, dummy3,  branchCl            )
    area = H%ClearFr * H%aClArea
    k    = k + Ars_L1K( area, H%aClRadi, gamma, srMw ) * branchCl
    !
    ! Assume BrNO3 is limiting, so recompute reaction rate accordingly
    k = kIIR1Ltd( C(ind_BrNO3), C(ind_SALACL), k )
  END FUNCTION BrNO3uptkBySALACL

  FUNCTION BrNO3uptkBySALCCL( H ) RESULT( k )
    !
    ! Computes rxn rate [1/s] of BrNO3 + SALCCL.
    !
    TYPE(HetState), INTENT(IN) :: H
    REAL(dp)                   :: k
    !
    REAL(dp) :: area, branch, branchCl, gamma, srMw
    REAL(dp) :: dummy1, dummy2, dummy3
    !
    k    = 0.0_dp
    srMw = SR_MW(ind_BrNO3)
    !
    ! First compute uptake of BrNO3 + SALCCL in tropospheric cloud
    IF ( .not. H%stratBox ) THEN
       !
       ! Compute BrNO3 + BrSALA uptake rate & branching ratio
       CALL Gam_BrNO3_Aer(                                      &
            H, H%Br_conc_Cld, H%Cl_conc_Cld, H%I_conc_Cld,      &
            gamma, dummy1, dummy2, dummy3, branchCl             )
       branch = branchCl * H%frac_Cl_CldC
       !
       ! Compute BrNO3 + SALCCL uptake rate accounting for cloud fraction
       k = k + CloudHet( H, srMw, gamma, 0.0_dp, branch, 0.0_dp )
    ENDIF
    !
    ! Compute uptake rate of BrNO3 + SALCCL in clear sky
    CALL Gam_BrNO3_Aer(                                      &
         H, H%Br_conc_SSA, H%Cl_conc_SSA, H%I_conc_SSA,      &
         gamma, dummy1, dummy2, dummy3,  branchCl            )
    area = H%ClearFr * H%xArea(SSC)
    k    = k + Ars_L1K( area, H%xRadi(SSC), gamma, srMw ) * branchCl
    !
    ! Assume ClNO3 is limiting, so recompute reaction rate accordingly
    k = kIIR1Ltd( C(ind_BrNO3), C(ind_SALCCL), k )
  END FUNCTION BrNO3uptkBySALCCL



  FUNCTION BrNO3uptkByAERIA( H ) RESULT( k )
    !
    ! Computes rxn rate [1/s] of BrNO3 + AERIA.
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! Rxn rate [1/s]
    !
    REAL(dp) :: area, branch, branchI, gamma, srMw
    REAL(dp) :: dummy1, dummy2, dummy3
    !
    k    = 0.0_dp
    srMw = SR_MW(ind_BrNO3)
    !
    ! First compute uptake of BrNO3 + AERIA in tropospheric cloud
    IF ( .not. H%stratBox ) THEN
       !
       ! Compute BrNO3 + SALACL uptake rate & branching ratio
       CALL Gam_BrNO3_Aer(                                      &
            H, H%Br_conc_Cld, H%Cl_conc_Cld, H%I_conc_Cld,      &
            gamma, dummy1, dummy2, dummy3, branchI             )
       branch = branchI * H%frac_I_CldA
       !
       ! Compute BrNO3 + AERIA uptake rate accounting for cloud fraction
       k = k + CloudHet( H, srMw, gamma, 0.0_dp, branch, 0.0_dp )
    ENDIF
    !
    ! Compute uptake rate of BrNO3 + AERIA in clear sky
    CALL Gam_BrNO3_Aer(                                      &
         H, H%Br_conc_SSA, H%Cl_conc_SSA, H%I_conc_SSA,      &
         gamma, dummy1, dummy2, dummy3,  branchI            )
    area = H%ClearFr * H%aClArea
    k    = k + Ars_L1K( area, H%aClRadi, gamma, srMw ) * branchI
    !
    ! Assume BrNO3 is limiting, so recompute reaction rate accordingly
    k = kIIR1Ltd( C(ind_BrNO3), C(ind_AERIA), k )
  END FUNCTION BrNO3uptkByAERIA

  FUNCTION BrNO3uptkByAERIC( H ) RESULT( k )
    !
    ! Computes rxn rate [1/s] of BrNO3 + AERIC.
    !
    TYPE(HetState), INTENT(IN) :: H
    REAL(dp)                   :: k
    !
    REAL(dp) :: area, branch, branchI, gamma, srMw
    REAL(dp) :: dummy1, dummy2, dummy3
    !
    k    = 0.0_dp
    srMw = SR_MW(ind_BrNO3)
    !
    ! First compute uptake of BrNO3 + AERIC in tropospheric cloud
    IF ( .not. H%stratBox ) THEN
       !
       ! Compute BrNO3 + AERIC uptake rate & branching ratio
       CALL Gam_BrNO3_Aer(                                      &
            H, H%Br_conc_Cld, H%Cl_conc_Cld, H%I_conc_Cld,      &
            gamma, dummy1, dummy2, dummy3, branchI             )
       branch = branchI * H%frac_I_CldC
       !
       ! Compute BrNO3 + AERIC uptake rate accounting for cloud fraction
       k = k + CloudHet( H, srMw, gamma, 0.0_dp, branch, 0.0_dp )
    ENDIF
    !
    ! Compute uptake rate of BrNO3 + AERIC in clear sky
    CALL Gam_BrNO3_Aer(                                      &
         H, H%Br_conc_SSA, H%Cl_conc_SSA, H%I_conc_SSA,      &
         gamma, dummy1, dummy2, dummy3,  branchI            )
    area = H%ClearFr * H%xArea(SSC)
    k    = k + Ars_L1K( area, H%xRadi(SSC), gamma, srMw ) * branchI
    !
    ! Assume ClNO3 is limiting, so recompute reaction rate accordingly
    k = kIIR1Ltd( C(ind_BrNO3), C(ind_AERIC), k )
  END FUNCTION BrNO3uptkByAERIC



  !=========================================================================
  ! Hetchem rate-law functions for ClNO2
  !=========================================================================

  SUBROUTINE Gam_ClNO2( H, radius, pH, C_Cl, C_Br, gamma, branchCl, branchBr )
    !
    ! Calculates reactive uptake coefficient [1] for
    ! ClNO2 + Cl- and ClNO2 + Br-.
    !
    TYPE(HetState), INTENT(IN)   :: H            ! Hetchem State
    REAL(dp),       INTENT(IN)   :: Radius       ! Radius [cm]
    REAL(dp),       INTENT(IN)   :: C_Cl         ! Cl- conc [mol/L]
    REAL(dp),       INTENT(IN)   :: C_Br         ! Br- conc [mol/L]
    REAL(dp),       INTENT(IN)   :: pH           ! H+ conc
    REAL(dp),       INTENT(OUT)  :: gamma        ! Rxn prob [1]
    REAL(dp),       INTENT(OUT)  :: branchCl     ! Branching ratio, Cl path
    REAL(dp),       INTENT(OUT)  :: branchBr     ! Branching ratio, Br path
    !
    REAL(dp), PARAMETER :: INV_AB = 1.0_dp / 0.01_dp ! 1/mass accom coeff
    REAL(dp), PARAMETER :: D_l    = 1.0e-5_dp        ! Liq phase diffusion coef
    !
    REAL(dp) :: cavg, gb_tot, H_X, k_Cl
    REAL(dp) :: k_Br, k_tot,  l_r, M_X
    !
    ! Thermal velocity (cm/s)
    M_X      = MW(ind_ClNO2) * 1.0e-3_dp
    cavg     = SQRT( EIGHT_RSTARG_T / ( H%Pi * M_X ) ) * 100.0_dp
    !
    ! Henry's law [M/bar]
    H_X      = 4.5e-2_dp * CON_ATM_BAR
    !
    ! Reaction rates (Cl path, Br path, total)
    k_Cl     = 1.0e+7_dp * C_Cl
    IF ( pH >= 2.0_dp ) k_Cl = 0.0_dp
    k_Br     = ( 1.01e-1_dp / ( H_X * H_X * D_l ) ) * C_Br
    k_tot    = k_Cl + k_Br
    !
    ! Uptake coefficient [1] and branching ratios [1] for Cl, Br paths
    ! Prevent div by zero
    gamma    = 0.0_dp
    branchCl = 0.0_dp
    branchBr = 0.0_dp
    IF ( k_tot > 0.0_dp ) THEN
       l_r      = SQRT( D_l / k_tot )
       gb_tot   = FOUR_R_T * H_X * l_r * k_tot / cavg
       gb_tot   = gb_tot * ReactoDiff_Corr( radius, l_r )
       gamma    = 1.0_dp / ( INV_AB +  1.0_dp / gb_tot )
       branchCl = k_Cl   / k_tot
       branchBr = k_Br   / k_tot
    ENDIF
  END SUBROUTINE Gam_ClNO2

  FUNCTION ClNO2uptkByBrSALA( H ) RESULT( k )
    !
    ! Computes the uptake rate [1/s] of ClNO2 + BrSALA.
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! Rxn rate [1/s]
    !
    REAL(dp) :: area,     gamma, branch
    REAL(dp) :: branchBr, dummy, srMw
    !
    k    = 0.0_dp
    srMw = SR_MW(ind_ClNO2)
    !
    ! ClNO2 + BrSALA uptake rate [1/s] in tropospheric cloud
    IF ( .not. H%stratBox ) THEN
       CALL Gam_ClNO2(                                                       &
            H,             H%rLiq, H%phCloud, H%Cl_conc_Cld,                 &
            H%Br_conc_Cld, gamma,  dummy,     branchBr                      )
       branch = branchBr * H%frac_Br_CldA
       k      = k + CloudHet( H, srMw, gamma, 0.0_dp, branch, 0.0_dp )
    ENDIF
    !
    ! ClNO2 + BrSALA uptake rate [1/s] on fine sea salt aerosol, in clear sky
    CALL Gam_ClNO2(                                                          &
         H,             H%aClRadi,  H%phSSA(1), H%Cl_conc_SSA,               &
         H%Br_Conc_SSA, gamma,      dummy,      branchBr                    )
    area = H%ClearFr * H%aClArea
    k    = k + Ars_L1K( area, H%aClRadi, gamma, srMw ) * branchBr

    ! Assume ClNO2 is limiting, so recompute reaction rate accordingly
    k = kIIR1Ltd( C(ind_ClNO2), C(ind_BrSALA), k )
  END FUNCTION ClNO2uptkByBrSALA

  FUNCTION ClNO2uptkByBrSALC( H ) RESULT( k )
    !
    ! Computes the uptake rate [1/s] of ClNO2 + BrSALC.
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! Rxn rate [1/s]
    !
    REAL(dp) :: area,     gamma, branch
    REAL(dp) :: branchBr, dummy, srMw
    !
    k    = 0.0_dp
    srMw = SR_MW(ind_ClNO2)
    !
    ! ClNO2 + BrSALA uptake rate [1/s] in tropospheric cloud
    IF ( .not. H%stratBox ) THEN
       CALL Gam_ClNO2(                                                       &
            H,             H%rLiq, H%phCloud, H%Cl_conc_Cld,                 &
            H%Br_conc_Cld, gamma,  dummy,     branchBr                      )
       branch = branchBr * H%frac_Br_CldC
       k      = k + CloudHet( H, srMw, gamma, 0.0_dp, branch, 0.0_dp )
    ENDIF
    !
    ! ClNO2 + BrSALA uptake rate [1/s] on fine sea salt aerosol, in clear sky
    CALL Gam_ClNO2(                                                          &
         H,             H%xRadi(SSC), H%phSSA(2), H%Cl_conc_SSC,             &
         H%Br_Conc_SSC, gamma,        dummy,      branchBr                  )
    area = H%ClearFr * H%xArea(SSC)
    k    = k + Ars_L1K( area, H%xRadi(SSC), gamma, srMw ) * branchBr

    ! Assume ClNO2 is limiting, so recompute reaction rate accordingly
    k = kIIR1Ltd( C(ind_ClNO2), C(ind_BrSALC), k )
  END FUNCTION ClNO2uptkByBrSALC

  FUNCTION ClNO2uptkByHBr( H ) RESULT( k )
    !
    ! Computes the uptake rate [1/s] of ClNO2 + HCl.
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! Rxn rate [1/s]
    !
    REAL(dp) :: gamma, branch, branchBr, dummy, srMw
    !
    k    = 0.0_dp
    srMw = SR_MW(ind_ClNO2)
    !
    ! ClNO2 + HCl uptake rate [1/s] in tropospheric cloud
    IF ( .not. H%stratBox ) THEN
       CALL Gam_ClNO2(                                                       &
            H,             H%rLiq, H%phCloud, H%Cl_conc_Cld,                 &
            H%Br_conc_Cld, gamma,  dummy,     branchBr                      )
       branch = branchBr * H%frac_Br_CldG
       k      = k + CloudHet( H, srMw, gamma, 0.0_dp, branch, 0.0_dp )
    ENDIF
    !
    ! Assume ClNO2 is limiting, so recompute reaction rate accordingly
    k = kIIR1Ltd( C(ind_ClNO2), C(ind_HBr), k )
  END FUNCTION ClNO2uptkByHBr

  FUNCTION ClNO2uptkBySALACL( H ) RESULT( k )
    !
    ! Computes the uptake rate [1/s] of ClNO2 + SALACL.
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! Rxn rate [1/s]
    !
    REAL(dp) :: area,     gamma, branch
    REAL(dp) :: branchCl, dummy, srMw
    !
    k    = 0.0_dp
    srMw = SR_MW(ind_ClNO2)
    !
    ! ClNO2 + SALACl uptake rate [1/s] in tropospheric cloud
    IF ( .not. H%stratBox ) THEN
       CALL Gam_ClNO2(                                                       &
            H,             H%rLiq, H%phCloud, H%Cl_conc_Cld,                 &
            H%Br_conc_Cld, gamma,  branchCl,  dummy                         )
       branch = branchCl * H%frac_Cl_CldA
       k      = k + CloudHet( H, srMw, gamma, 0.0_dp, branch, 0.0_dp )
    ENDIF
    !
    ! ClNO2 + SALACL uptake rate [1/s] on fine sea salt aerosol, in clear sky
    CALL Gam_ClNO2(                                                          &
         H,             H%aClRadi,  H%phSSA(1), H%Cl_conc_SSA,               &
         H%Br_Conc_SSA, gamma,      branchCl,   dummy                       )
    area = H%ClearFr * H%aClArea
    k    = k + Ars_L1K( area, H%aClRadi, gamma, srMw ) * branchCl

    ! Assume ClNO2 is limiting, so recompute reaction rate accordingly
    k = kIIR1Ltd( C(ind_ClNO2), C(ind_SALACL), k )
  END FUNCTION ClNO2uptkBySALACL

  FUNCTION ClNO2uptkBySALCCL( H ) RESULT( k )
    !
    ! Computes the uptake rate [1/s] of ClNO2 + SALACL.
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! Rxn rate [1/s]
    !
    REAL(dp) :: area,     gamma, branch
    REAL(dp) :: branchCl, dummy, srMw
    !
    k    = 0.0_dp
    srMw = SR_MW(ind_ClNO2)
    !
    ! ClNO2 + SALCCL uptake rate [1/s] in tropospheric cloud
    IF ( .not. H%stratBox ) THEN
       CALL Gam_ClNO2(                                                       &
            H,             H%rLiq, H%phCloud, H%Cl_conc_Cld,                 &
            H%Br_conc_Cld, gamma,  branchCl,  dummy                         )
       branch = branchCl * H%frac_Cl_CldC
       k      = k + CloudHet( H, srMw, gamma, 0.0_dp, branch, 0.0_dp )
    ENDIF
    !
    ! Assume ClNO2 is limiting, so recompute reaction rate accordingly
    k = kIIR1Ltd( C(ind_ClNO2), C(ind_SALCCL), k )
  END FUNCTION ClNO2uptkBySALCCL

  FUNCTION ClNO2uptkByHCl( H ) RESULT( k )
    !
    ! Computes the uptake rate [1/s] of ClNO2 + HCl.
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! Rxn rate [1/s]
    !
    REAL(dp) :: gamma, branch, branchCl, dummy, srMw
    !
    k    = 0.0_dp
    srMw = SR_MW(ind_ClNO2)
    !
    ! ClNO2 + HCl uptake rate [1/s] in tropospheric cloud
    IF ( .not. H%stratBox ) THEN
       CALL Gam_ClNO2(                                                       &
            H,             H%rLiq, H%phCloud, H%Cl_conc_Cld,                 &
            H%Br_conc_Cld, gamma,  branchCl,  dummy                         )
       branch = branchCl * H%frac_Cl_CldG
       k      = k + CloudHet( H, srMw, gamma, 0.0_dp, branch, 0.0_dp )
    ENDIF
    !
    ! Assume ClNO2 is limiting, so recompute reaction rate accordingly
    k = kIIR1Ltd( C(ind_ClNO2), C(ind_HCl), k )
  END FUNCTION ClNO2uptkByHCl

  !=========================================================================
  ! Hetchem rate-law functions for ClNO3
  !=========================================================================

  SUBROUTINE Gam_ClNO3_Aer( H, C_Br, C_Cl, C_I, gamma, branchBr, branchCl, branchI, branchH2O   )
    !
    ! Calculates reactive uptake coefficients [1] for ClNO3 + Br-, ClNO3 + Cl-, ClNO3+I,.
    ! and ClNO3 + H2O.
    ! Adding Cl- did not increase the rate beyond ClNO3 + H2O,
    ! so this isn't calculated separately
    !
    !
    TYPE(HetState), INTENT(IN) :: H
    REAL(dp), INTENT(IN)       :: C_Br     ! Br concentration (mol/L)
    REAL(dp), INTENT(IN)       :: C_Cl     ! Cl concentration (mol/L) [ARM]
    REAL(dp), INTENT(IN)       :: C_I      ! I concentration (mol/L) [ARM]

    REAL(dp), INTENT(OUT)      :: gamma    ! Rxn prob [1]
    REAL(dp), INTENT(OUT)      :: branchBr ! ClNO3 + HBr- branch ratio [1]
    REAL(dp), INTENT(OUT)      :: branchCl ! ClNO3 + HCl- branch ratio [1][ARM]
    REAL(dp), INTENT(OUT)      :: branchI  ! ClNO3 + HI- branch ratio [1][ARM]
    REAL(dp), INTENT(OUT)      :: branchH2O ! ClNO3 + H2O branch ratio [1][ARM]

    !
    REAL(dp), PARAMETER :: INV_AB = 1.0_dp / 0.108_dp   ! 1 / mass accum coeff
    REAL(dp), PARAMETER :: K_0    = 1.2e+5_dp ** 2.0_dp ! H2k0 K_0 is the rate of H2O + ClNO3
    ! H2k0 where H=henry's law constant and k0 = first-order rate
    ! constant for uptake of ClNO3 in H2O
    ! The product of H and sqrt(k0) is experimentally determined (see IUPAC)
    REAL(dp), PARAMETER :: D_l    = 5.0e-6_dp           ! Deiber et al 2004
                                                        ! Aq. phase diff. coeff.
    !
    REAL(dp) :: M_X, cavg, k_Br, k_I, k_tot, gb0, gb2, gb_tot !gbr
    !
    ! thermal velocity (cm/s)
    M_X      = MW(ind_ClNO3) * 1.0e-3_dp
    cavg     = SQRT( EIGHT_RSTARG_T / ( H%PI * M_X ) ) * 100.0_dp
    !
    ! H2k2br cm2 s-1. H=henry's law constant, k2 = second order rate
    ! constant for ClNO3+Br
    ! This is similar to K_0 above. k0 = k2 * [Br-]
    k_Br     = 1.0e+12_dp * C_Br
    k_I      = 1.0e+12_dp * C_I ! [ARM] same as bromine

    ! Calculate gb1 for ClNO3 + Cl-
    ! Following [Deiber et al., 2004], gamma is not significantly different
    ! from ClNO3 + H2O (gamma = 0.0244) independent of Cl- concentration,
    ! but Cl2 rather than HOCl formed. gb2 can be calculated reversely from
    ! gb1 = gb0 hydrolysis
    gb0      = FOUR_R_T * 1.2e+5_dp * SQRT( D_l ) / cavg
    ! k_tot is the first order rate constant for the sum of ClNO3+H2O and ClNO3+Br-
    !
    k_tot    = K_0 + k_Br  + k_I        !H2(k0+k2Br) [ARM] K_0 is rate for H2O and Cl
    ! Prevent div by zero [ARM, added if statement]
    gamma    = 0.0_dp
    branchCl = 0.0_dp
    branchBr = 0.0_dp
    branchI  = 0.0_dp
    branchH2O  = 0.0_dp
    IF ( k_tot > 0.0_dp ) THEN
    	gb_tot   = FOUR_R_T * SQRT( k_tot * D_l ) / cavg
    	!
    	! Reaction probability for ClNO3 + Br- [1]
    	gamma    = 1.0_dp / ( INV_AB + 1.0_dp / gb_tot )
    	!
    	! Branching ratio for ClNO3 + HBr-/HCl/HI
    	! NOTE: Previously, ClNO3 + Cl- branch ratio = 1.0 - branchBr but now four-way branch where branchLiq and branchCl are the same
    	branchBr = k_Br / k_tot
    	branchCl = 0.5_dp*K_0 / k_tot
    	branchI  = k_I / k_tot
        branchH2O = branchCl
    ENDIF
  END SUBROUTINE Gam_ClNO3_Aer

  SUBROUTINE Gam_ClNO3_Ice( H, gamma, brHCl, brHBr, brH2O )
    !
    ! Computes the reactive uptake probability and branching ratio
    ! for ClNO3 + H2O, ClNO3 + HCl, and ClNO3 + HBr in ice clouds
    !
    TYPE(HetState), INTENT(IN)  :: H             ! Hetchem State
    REAL(dp),       INTENT(OUT) :: gamma         ! Uptake prob [1]
    REAL(dp),       INTENT(OUT) :: brHCl         ! ClNO3 + HCl branch ratio
    REAL(dp),       INTENT(OUT) :: brHBr         ! ClNO3 + HBr branch ratio
    REAL(dp),       INTENT(OUT) :: brH2O         ! ClNO3 + H2O branch ratio
    !
    REAL(dp), PARAMETER :: twenty = 1.0_dp / 0.5_dp
    !
    REAL(dp) :: cavg, g1, g2, g3, H2Os, kks, M_X
    !
    ! ClNO3 + HCl uptake probability [1]
    g1    = 0.24_dp * H%HCl_theta
    !
    ! ClNO3 + HBr uptake probability [1]
    g2    = 0.56_dp * H%HBr_theta
    !
    ! ClNO3 + H2O uptake probability [1]
    M_X   = MW(ind_ClNO3) * 1.0e-3_dp
    cavg  = SQRT( EIGHT_RSTARG_T / ( H%PI * M_X ) ) * 100.0_dp
    H2Os  = 1e+15_dp - ( 3.0_dp * 2.7e+14_dp * H%HNO3_theta )
    kks   = 4.0_dp * 5.2e-17_dp * EXP( 2032.0_dp / TEMP )
    g3    = 1.0_dp / ( twenty + cavg / ( kks * H2Os ) )   ! 1.0/0.5 = 20
    !
    ! Total reaction probability
    gamma = g1 + g2 + g3
    !
    ! Branching ratios for each path (HCl, HBr, H2O)
    brHCl = g1 / gamma
    brHBr = g2 / gamma
    brH2O = g3 / gamma
  END SUBROUTINE Gam_ClNO3_Ice

  FUNCTION ClNO3uptkByH2O( H ) RESULT( k )
    !
    ! Computes the hydrolysis reaction rate [1/s] of ClNO3 + H2O.
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! Rxn rate [1/s]
    !
    REAL(dp) :: area, branchLiq,      branchH2O
    REAL(dp) :: branchIce,  dum1,     dum2
    REAL(dp) :: gamma,      gammaIce, srMw
    REAL(dp) :: dummy1, dummy2, dummy3
    !
    k    = 0.0_dp
    srMw = SR_MW(ind_ClNO3)
    !
    ! Rxn rate of ClNO3 + H2O on fine sea salt in clear sky
    CALL Gam_ClNO3_Aer(                                      &
         H, H%Br_conc_SSA, H%Cl_conc_SSA, H%I_conc_SSA,      &
         gamma, dummy1, dummy2, dummy3,  branchH2O         )

    area      = H%ClearFr * H%aClArea
    branchLiq = branchH2O
    k         = k + Ars_L1K( area, H%aClRadi, gamma, srMw ) * branchLiq
    !
    ! Rate of ClNO3 + H2O on stratospheric liquid aerosol
    k = k + H%xArea(SLA) * H%KHETI_SLA(ClNO3_plus_H2O)
    !
    ! Rate of ClNO3 + H2O on irregular ice cloud
    gamma = 0.3_dp                               ! Rxn prob, ice [1]
    IF ( H%NatSurface ) gamma = 0.004_dp         ! Rxn prob, NAT [1]
    k = k + Ars_L1K( H%xArea(IIC), H%xRadi(IIC), gamma, srMw )
    !
    IF ( .not. H%stratBox ) THEN
       !
       ! ClNO3 + H2O uptake prob [1] in liquid tropospheric cloud
       CALL Gam_ClNO3_Aer(                                          &
            H, H%Br_conc_Cld, H%Cl_conc_Cld, H%I_conc_Cld,            &
            gamma, dummy1, dummy2, dummy3, branchH2O           ) 
       branchLiq = branchH2O
       !
       ! ClNO3 + H2O uptake prob [1] in tropospheric ice cloud
       CALL Gam_ClNO3_Ice( H, gammaIce, dum1, dum2, branchIce )
       !
       ! ClNO3 + H2O rxn rate in cloudy tropopsheric grid box
       k = k + CloudHet( H, srMw, gamma, gammaIce, branchLiq, branchIce )
    ENDIF
    !
    ! Assume ClNO3 is limiting, so recompute reaction rate accordingly
    k = kIIR1Ltd( C(ind_ClNO3), C(ind_H2O), k )
  END FUNCTION ClNO3uptkByH2O

  FUNCTION ClNO3uptkByHCl( H ) RESULT( k )
    !
    ! Computes the rate [1/s] of ClNO3(g) + HCl(l,s).
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! Rxn rate [1/s]
    !
    REAL(dp) :: branchIce, dum1,     dum2
    REAL(dp) :: gamma,     gammaIce, srMw
    REAL(dp) :: branchLiq, branchCl ![ARM]
    REAL(dp) :: dummy1, dummy2, dummy3

    !
    k    = 0.0_dp
    srMw = SR_MW(ind_ClNO3)
    !
    IF ( H%stratBox ) THEN
       !
       ! Rxn rate of ClNO3 + HCl on tropospheric sulfate in stratosphere
       gamma = 0.1e-4_dp
       k = k + Ars_L1K( H%xArea(SUL), H%xRadi(SUL), gamma, srMw )
       !
       ! Rate of ClNO3 + HCl on stratospheric liquid aerosol
       k = k + H%xArea(SLA) * H%KHETI_SLA(ClNO3_plus_HCl)
       !
       ! Rate of ClNO3 + HCl on irregular ice cloud
       gamma = 0.3_dp                               ! Rxn prob, ice [1]
       IF ( H%NatSurface ) gamma = 0.2_dp           ! Rxn prob, NAT [1]
       k = k + Ars_L1K( H%xArea(IIC), H%xRadi(IIC), gamma, srMw )
    ELSE
       !
       ! NOTE: No ClNO3 + HCl uptake in tropospheric liquid cloud
       ! Include ClNO3 + HCl uptake in tropospheric liquid cloud
       CALL Gam_ClNO3_Aer(                                      &
            H, H%Br_conc_Cld, H%Cl_conc_Cld, H%I_conc_Cld,      &
            gamma, dummy1, dummy2, dummy3,  branchCl           )
       branchLiq = branchCl * H%frac_Cl_CldG  !Used to be 1-branch but I think thats for H2O {BUG}
       !
       ! ClNO3 + HCl uptake rate in tropospheric ice cloud
       CALL Gam_ClNO3_Ice( H, gammaIce, branchIce, dum1, dum2 )
!       k = k + CloudHet( H, srMw, 0.0_dp, gammaIce, 0.0_dp, branchIce )
       k = k + CloudHet( H, srMw, gamma, gammaIce, branchLiq, branchIce )
    ENDIF
    !
    ! Assume ClNO3 is limiting, so recompute reaction rate accordingly
    k = kIIR1Ltd( C(ind_ClNO3), C(ind_HCl), k )
  END FUNCTION ClNO3uptkByHCl

  FUNCTION ClNO3uptkByHBr( H ) RESULT( k )
    !
    ! Computes the reaction rate [1/s] of ClNO3(g) + HBr-.
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! Rxn rate [1/s]
    !
    REAL(dp) :: branchBr,  branchLiq, branchIce, dum1
    REAL(dp) :: dum2,     gamma,     gammaIce,  srMw
    REAL(dp) :: dummy1, dummy2, dummy3

    !
    k    = 0.0_dp
    srMw = SR_MW(ind_ClNO3)
    !
    IF ( H%stratBox ) THEN
       !
       ! ClNO3 + HBr uptake rate on stratospheric liquid aerosol
       k = k + H%xArea(SLA) * H%KHETI_SLA(ClNO3_plus_HBr)
       !
       ! ClNO3 + HBr uptake rate  on irregular ice cloud
       gamma = 0.3_dp             ! Rxn prob, ice and NAT [1]
       k = k + Ars_L1K( H%xArea(IIC), H%xRadi(IIC), gamma, srMw )
    ELSE
       !
       ! ClNO3 + HBr uptake rate in tropospheric liquid cloud
       CALL Gam_ClNO3_Aer(                                      &
            H, H%Br_conc_Cld, H%Cl_conc_Cld, H%I_conc_Cld,      &
            gamma, dummy1, dummy2, dummy3,  branchBr            )
       branchLiq = branchBr * H%frac_Br_CldG
       !
       ! ClNO3 + HBr uptake rate in tropospheric ice cloud
       CALL Gam_ClNO3_Ice( H, gammaIce, dum1, branchIce, dum2 )
       !
       ! ClNO3 + HBr overall uptake rate, accounting for cloud fraction
       k = CloudHet( H, srMw, gamma, gammaIce, branchLiq, branchIce )
    ENDIF
    !
    ! Assume ClNO3 is limiting, so recompute reaction rate accordingly
    k = kIIR1Ltd( C(ind_ClNO3), C(ind_HBr), k )

    ! Force to zero if HetRate flag is turned on
    IF ( H%TurnOffHetRates ) k = 0.0_dp

  END FUNCTION ClNO3uptkByHBr




  FUNCTION ClNO3uptkByHI( H ) RESULT( k )
    !
    ! Computes the reaction rate [1/s] of ClNO3(g) + HI-.
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! Rxn rate [1/s]
    !
    REAL(dp) :: branchI, branchLiq, branchIce, dum1
    REAL(dp) :: dum2,     gamma,     gammaIce,  srMw
    REAL(dp) :: dummy1, dummy2, dummy3

    !
    k    = 0.0_dp
    srMw = SR_MW(ind_ClNO3)
    !
    IF ( H%stratBox ) THEN
       !
       ! ClNO3 + HI uptake rate on stratospheric liquid aerosol
       k = k + H%xArea(SLA) * H%KHETI_SLA(ClNO3_plus_HI)
       !
       ! ClNO3 + HBr uptake rate  on irregular ice cloud
       gamma = 0.3_dp             ! Rxn prob, ice and NAT [1]
       k = k + Ars_L1K( H%xArea(IIC), H%xRadi(IIC), gamma, srMw )
    ELSE
       !
       ! ClNO3 + HI uptake rate in tropospheric liquid cloud
       CALL Gam_ClNO3_Aer(                                      &
            H, H%Br_conc_Cld, H%Cl_conc_Cld, H%I_conc_Cld,      &
            gamma, dummy1, dummy2, dummy3,  branchI            )
       branchLiq = branchI * H%frac_I_CldG
       !
       ! ClNO3 + HBr uptake rate in tropospheric ice cloud
       CALL Gam_ClNO3_Ice( H, gammaIce, dum1, branchIce, dum2 )
       !
       ! ClNO3 + HI overall uptake rate, accounting for cloud fraction
       k = CloudHet( H, srMw, gamma, gammaIce, branchLiq, branchIce )
    ENDIF
    !
    ! Assume ClNO3 is limiting, so recompute reaction rate accordingly
    k = kIIR1Ltd( C(ind_ClNO3), C(ind_HI), k )

    ! Force to zero if HetRate flag is turned on
    IF ( H%TurnOffHetRates ) k = 0.0_dp

  END FUNCTION ClNO3uptkByHI






  FUNCTION ClNO3uptkByBrSALA( H ) RESULT( k )
    !
    ! Computes rxn rate [1/s] of ClNO3 + BrSALA.
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! Rxn rate [1/s]
    !
    REAL(dp) :: area, branch, branchBr, gamma, srMw
    REAL(dp) :: dummy1, dummy2, dummy3

    !
    k    = 0.0_dp
    srMw = SR_MW(ind_ClNO3)
    !
    ! First compute uptake of ClNO3 + BrSALA in tropospheric cloud
    IF ( .not. H%stratBox ) THEN
       !
       ! Compute ClNO3 + BrSALA uptake rate & branching ratio
       CALL Gam_ClNO3_Aer(                                      &
            H, H%Br_conc_Cld, H%Cl_conc_Cld, H%I_conc_Cld,      &
            gamma, dummy1, dummy2, dummy3,  branchBr            )
       branch = branchBr * H%frac_Br_CldA
       !
       ! Compute ClNO3 + BrSALA uptake rate accounting for cloud fraction
       k = k + CloudHet( H, srMw, gamma, 0.0_dp, branch, 0.0_dp )
    ENDIF
    !
    ! Compute uptake rate of ClNO3 + BrSALA in clear sky
    CALL Gam_ClNO3_Aer(                                      &
         H, H%Br_conc_SSA, H%Cl_conc_SSA, H%I_conc_SSA,      &
         gamma, dummy1, dummy2, dummy3,  branchBr           )

    area = H%ClearFr * H%aClArea
    k    = k + Ars_L1K( area, H%aClRadi, gamma, srMw ) * branchBr !is this supposed to be branch or branchBr

    !
    ! Assume ClNO3 is limiting, so recompute reaction rate accordingly
    k = kIIR1Ltd( C(ind_ClNO3), C(ind_BrSALA), k )

    ! Force to zero if HetRate flag is turned on
    IF ( H%TurnOffHetRates ) k = 0.0_dp

  END FUNCTION ClNO3uptkByBrSALA

  FUNCTION ClNO3uptkByBrSALC( H ) RESULT( k )
    !
    ! Computes rxn rate [1/s] of ClNO3 + BrSALC.
    !
    TYPE(HetState), INTENT(IN) :: H
    REAL(dp)                   :: k
    !
    REAL(dp) :: area, branch, branchBr, gamma, srMw
    REAL(dp) :: dummy1, dummy2, dummy3

    !
    k    = 0.0_dp
    srMw = SR_MW(ind_ClNO3)
    !
    ! First compute uptake of ClNO3 + BrSALA in tropospheric cloud
    IF ( .not. H%stratBox ) THEN
       !
       ! Compute ClNO3 + BrSALA uptake rate & branching ratio
       CALL Gam_ClNO3_Aer(                                      &
            H, H%Br_conc_Cld, H%Cl_conc_Cld, H%I_conc_Cld,      &
            gamma, dummy1, dummy2, dummy3,  branchBr            )

       branch = branchBr * H%frac_Br_CldC
       !
       ! Compute ClNO3 + BrSALA uptake rate accounting for cloud fraction
       k = k + CloudHet( H, srMw, gamma, 0.0_dp, branch, 0.0_dp )
    ENDIF
    !
    ! Compute uptake rate of ClNO3 + BrSALA in clear sky
    CALL Gam_ClNO3_Aer(                                      &
         H, H%Br_conc_SSA, H%Cl_conc_SSA, H%I_conc_SSA,      &
         gamma, dummy1, dummy2, dummy3,  branchBr           )
    area = H%ClearFr * H%xArea(SSC)
    k    = k + Ars_L1K( area, H%xRadi(SSC), gamma, srMw ) * branch !is this supposed to be branch or branchBr
    !
    ! Assume ClNO3 is limiting, so recompute reaction rate accordingly
    k = kIIR1Ltd( C(ind_ClNO3), C(ind_BrSALC), k )

    ! Force to zero if HetRate flag is turned on
    IF ( H%TurnOffHetRates ) k = 0.0_dp

  END FUNCTION ClNO3uptkByBrSALC


  FUNCTION ClNO3uptkBySALACL( H ) RESULT( k )
    !
    ! Computes rxn rate [1/s] of ClNO3 + SALACL.
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! Rxn rate [1/s]
    !
    REAL(dp) :: area, branch, branchCl, gamma, srMw
    REAL(dp) :: dummy1, dummy2, dummy3
    !
    k    = 0.0_dp
    srMw = SR_MW(ind_ClNO3)
    !
    ! First compute uptake of ClNO3 + SALACL in tropospheric cloud
    IF ( .not. H%stratBox ) THEN
       !
       ! Compute ClNO3 + SALACL uptake rate & branching ratio
       CALL Gam_ClNO3_Aer(                                      &
            H, H%Br_conc_Cld, H%Cl_conc_Cld, H%I_conc_Cld,      &
            gamma, dummy1, dummy2, dummy3, branchCl             )
       branch = branchCl * H%frac_Cl_CldA
       !
       ! Compute ClNO3 + SALACL uptake rate accounting for cloud fraction
       k = k + CloudHet( H, srMw, gamma, 0.0_dp, branch, 0.0_dp )
    ENDIF
    !
    ! Compute uptake rate of ClNO3 + SALACL in clear sky
    CALL Gam_ClNO3_Aer(                                      &
         H, H%Br_conc_SSA, H%Cl_conc_SSA, H%I_conc_SSA,      &
         gamma, dummy1, dummy2, dummy3,  branchCl            )
    area = H%ClearFr * H%aClArea
    k    = k + Ars_L1K( area, H%aClRadi, gamma, srMw ) * branchCl
    !
    ! Assume ClNO3 is limiting, so recompute reaction rate accordingly
    k = kIIR1Ltd( C(ind_ClNO3), C(ind_SALACL), k )
  END FUNCTION ClNO3uptkBySALACL

  FUNCTION ClNO3uptkBySALCCL( H ) RESULT( k )
    !
    ! Computes rxn rate [1/s] of ClNO3 + SALCCL.
    !
    TYPE(HetState), INTENT(IN) :: H
    REAL(dp)                   :: k
    !
    REAL(dp) :: area, branch, branchCl, gamma, srMw
    REAL(dp) :: dummy1, dummy2, dummy3
    !
    k    = 0.0_dp
    srMw = SR_MW(ind_ClNO3)
    !
    ! First compute uptake of ClNO3 + SALCCL in tropospheric cloud
    IF ( .not. H%stratBox ) THEN
       !
       ! Compute ClNO3 + BrSALA uptake rate & branching ratio
       CALL Gam_ClNO3_Aer(                                      &
            H, H%Br_conc_Cld, H%Cl_conc_Cld, H%I_conc_Cld,      &
            gamma, dummy1, dummy2, dummy3, branchCl             )
       branch = branchCl * H%frac_Cl_CldC
       !
       ! Compute ClNO3 + SALCCL uptake rate accounting for cloud fraction
       k = k + CloudHet( H, srMw, gamma, 0.0_dp, branch, 0.0_dp )
    ENDIF
    !
    ! Compute uptake rate of ClNO3 + SALCCL in clear sky
    CALL Gam_ClNO3_Aer(                                      &
         H, H%Br_conc_SSA, H%Cl_conc_SSA, H%I_conc_SSA,      &
         gamma, dummy1, dummy2, dummy3,  branchCl            )
    area = H%ClearFr * H%xArea(SSC)
    k    = k + Ars_L1K( area, H%xRadi(SSC), gamma, srMw ) * branchCl
    !
    ! Assume ClNO3 is limiting, so recompute reaction rate accordingly
    k = kIIR1Ltd( C(ind_ClNO3), C(ind_SALCCL), k )
  END FUNCTION ClNO3uptkBySALCCL



  FUNCTION ClNO3uptkByAERIA( H ) RESULT( k )
    !
    ! Computes rxn rate [1/s] of ClNO3 + AERIA.
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! Rxn rate [1/s]
    !
    REAL(dp) :: area, branch, branchI, gamma, srMw
    REAL(dp) :: dummy1, dummy2, dummy3
    !
    k    = 0.0_dp
    srMw = SR_MW(ind_ClNO3)
    !
    ! First compute uptake of ClNO3 + AERIA in tropospheric cloud
    IF ( .not. H%stratBox ) THEN
       !
       ! Compute ClNO3 + SALACL uptake rate & branching ratio
       CALL Gam_ClNO3_Aer(                                      &
            H, H%Br_conc_Cld, H%Cl_conc_Cld, H%I_conc_Cld,      &
            gamma, dummy1, dummy2, dummy3, branchI             )
       branch = branchI * H%frac_I_CldA
       !
       ! Compute ClNO3 + AERIA uptake rate accounting for cloud fraction
       k = k + CloudHet( H, srMw, gamma, 0.0_dp, branch, 0.0_dp )
    ENDIF
    !
    ! Compute uptake rate of ClNO3 + AERIA in clear sky
    CALL Gam_ClNO3_Aer(                                      &
         H, H%Br_conc_SSA, H%Cl_conc_SSA, H%I_conc_SSA,      &
         gamma, dummy1, dummy2, dummy3,  branchI            )
    area = H%ClearFr * H%aClArea
    k    = k + Ars_L1K( area, H%aClRadi, gamma, srMw ) * branchI
    !
    ! Assume ClNO3 is limiting, so recompute reaction rate accordingly
    k = kIIR1Ltd( C(ind_ClNO3), C(ind_AERIA), k )
  END FUNCTION ClNO3uptkByAERIA

  FUNCTION ClNO3uptkByAERIC( H ) RESULT( k )
    !
    ! Computes rxn rate [1/s] of ClNO3 + AERIC.
    !
    TYPE(HetState), INTENT(IN) :: H
    REAL(dp)                   :: k
    !
    REAL(dp) :: area, branch, branchI, gamma, srMw
    REAL(dp) :: dummy1, dummy2, dummy3
    !
    k    = 0.0_dp
    srMw = SR_MW(ind_ClNO3)
    !
    ! First compute uptake of ClNO3 + AERIC in tropospheric cloud
    IF ( .not. H%stratBox ) THEN
       !
       ! Compute ClNO3 + AERIC uptake rate & branching ratio
       CALL Gam_ClNO3_Aer(                                      &
            H, H%Br_conc_Cld, H%Cl_conc_Cld, H%I_conc_Cld,      &
            gamma, dummy1, dummy2, dummy3, branchI             )
       branch = branchI * H%frac_I_CldC
       !
       ! Compute ClNO3 + AERIC uptake rate accounting for cloud fraction
       k = k + CloudHet( H, srMw, gamma, 0.0_dp, branch, 0.0_dp )
    ENDIF
    !
    ! Compute uptake rate of ClNO3 + AERIC in clear sky
    CALL Gam_ClNO3_Aer(                                      &
         H, H%Br_conc_SSA, H%Cl_conc_SSA, H%I_conc_SSA,      &
         gamma, dummy1, dummy2, dummy3,  branchI            )
    area = H%ClearFr * H%xArea(SSC)
    k    = k + Ars_L1K( area, H%xRadi(SSC), gamma, srMw ) * branchI
    !
    ! Assume ClNO3 is limiting, so recompute reaction rate accordingly
    k = kIIR1Ltd( C(ind_ClNO3), C(ind_AERIC), k )
  END FUNCTION ClNO3uptkByAERIC
















  !=========================================================================
  ! Hetchem rate-law functions for HBr
  !=========================================================================

  FUNCTION HBrUptkBySALA( H ) RESULT( k )
    !
    ! Computes uptake rate of HBr on fine sea salt (in clear-sky).
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
    REAL(dp)                   :: area, gamma    ! local vars
    !
    ! Exit if in the stratosphere
    k = 0.0_dp
    IF ( H%stratBox ) RETURN
    !
    area  = H%ClearFr * H%aClArea
    gamma = 1.3e-8_dp * EXP( 4290.0_dp / TEMP )
    k     = Ars_L1K( area, H%aClRadi, gamma, SR_MW(ind_HBr) )
  END FUNCTION HBrUptkBySALA

  FUNCTION HBrUptkBySALC( H ) RESULT( k )
    !
    ! Computes uptake rate of HBr on coarse sea salt (in clear-sky).
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
    REAL(dp)                   :: area, gamma    ! local vars
    !
    ! Exit if in the stratosphere
    k = 0.0_dp
    IF ( H%stratBox ) RETURN
    !
    area  = H%ClearFr * H%xArea(SSC)
    gamma = 1.3e-8_dp * EXP( 4290.0_dp / TEMP )
    k     = Ars_L1K( area, H%xRadi(SSC), gamma, SR_MW(ind_HBr) )
  END FUNCTION HBrUptkBySALC

  !=========================================================================
  ! Hetchem rate-law functions for HO2
  !=========================================================================

  FUNCTION HO2uptk1stOrd( H ) RESULT( k )
    !
    ! Computes the reaction rate [1/s] for 1st order uptake of HO2.
    !
    TYPE(HetState), INTENT(IN) :: H              ! HetChem State
    REAL(dp)                   :: srMw, k        ! sqrt(mol wt), rxn rate [1/s]
    !
    k    = 0.0_dp
    srMw = SR_MW(ind_HO2)
    !
    ! Uptake by various aerosol types
    k = k + Ars_L1k( H%xArea(DU1), H%xRadi(DU1), H%gamma_HO2, srMw )
    k = k + Ars_L1k( H%xArea(DU2), H%xRadi(DU2), H%gamma_HO2, srMw )
    k = k + Ars_L1k( H%xArea(DU3), H%xRadi(DU3), H%gamma_HO2, srMw )
    k = k + Ars_L1k( H%xArea(DU4), H%xRadi(DU4), H%gamma_HO2, srMw )
    k = k + Ars_L1k( H%xArea(DU5), H%xRadi(DU5), H%gamma_HO2, srMw )
    k = k + Ars_L1k( H%xArea(DU6), H%xRadi(DU6), H%gamma_HO2, srMw )
    k = k + Ars_L1k( H%xArea(DU7), H%xRadi(DU7), H%gamma_HO2, srMw )
    k = k + Ars_L1k( H%xArea(SUL), H%xRadi(SUL), H%gamma_HO2, srMw )
    k = k + Ars_L1k( H%xArea(BKC), H%xRadi(BKC), H%gamma_HO2, srMw )
    k = k + Ars_L1k( H%xArea(ORC), H%xRadi(ORC), H%gamma_HO2, srMw )
    k = k + Ars_L1k( H%xArea(SSA), H%xRadi(SSA), H%gamma_HO2, srMw )
    k = k + Ars_L1k( H%xArea(SSC), H%xRadi(SSC), H%gamma_HO2, srMw )
  END FUNCTION HO2uptk1stOrd

  !=========================================================================
  ! Hetchem rate-law functions for HOBr
  !=========================================================================

  FUNCTION Br2_Yield( Br_over_Cl ) RESULT( Y_Br2 )
    !
    ! Returns yield [1] of Br2 from the Br- / Cl- ratio.
    !
    REAL(dp), INTENT(IN) :: Br_over_Cl           ! Br- / Cl- ratio
    REAL(dp)             :: Y_Br2                ! local vars

    ! Yield of Br2
    Y_Br2 = 0.0_dp
    IF ( Br_over_Cl > 0.0_dp ) THEN
       Y_Br2 = 0.41_dp * LOG10( Br_over_Cl ) + 2.25_dp
       Y_Br2 = MAX( MIN( Y_Br2, 0.9_dp ), 0.0_dp )
    ENDIF
  END FUNCTION Br2_Yield

  FUNCTION I2_Yield( I_over_Cl ) RESULT( Y_I2 )
    !
    ! Returns yield [1] of I2 from the I- / Cl- ratio. [ARM] 2024/08/01
    !
    REAL(dp), INTENT(IN) :: I_over_Cl           ! I- / Cl- ratio
    REAL(dp)             :: Y_I2                ! local vars

    ! Yield of I2
    Y_I2 = 0.0_dp
    IF ( I_over_Cl > 0.0_dp ) THEN
       Y_I2 = 0.41_dp * LOG10( I_over_Cl ) + 2.25_dp
       Y_I2 = MAX( MIN( Y_I2, 0.9_dp ), 0.0_dp )
    ENDIF
  END FUNCTION I2_Yield

  SUBROUTINE Gam_HOBr_Aer( H,  gamma, radius, C_Hp, C_Clm, C_Brm, C_Im,  &
                           branchBr, branchCl, branchI                  )
    !
    ! Returns uptake probability [1] for HOBr on aerosols.
    !
    TYPE(HetState), INTENT(IN)  :: H             ! Hetchem State
    REAL(dp),       INTENT(IN)  :: radius        ! Aerosol radius
    REAL(dp),       INTENT(IN)  :: C_Hp          ! H+ concentration
    REAL(dp),       INTENT(IN)  :: C_Clm         ! Cl- concentration
    REAL(dp),       INTENT(IN)  :: C_Brm         ! Br- concentration
    REAL(dp),       INTENT(IN)  :: C_Im          ! I- concentration [ARM]
    REAL(dp),       INTENT(OUT) :: gamma         ! Uptake probability [1/s]
    REAL(dp),       INTENT(OUT) :: branchBr      ! HOBr + Br- branch ratio [1]
    REAL(dp),       INTENT(OUT) :: branchCl      ! HOBr + Cl- branch ratio [ARM]
    REAL(dp),       INTENT(OUT) :: branchI       ! HOBr + I- branch ratio [ARM]

    !
    REAL(dp) :: M_X,   cavg,      H_X
    REAL(dp) :: l_r,   C_Hp1,     C_Hp2, C_Hp3
    REAL(dp) :: k_tot, k_HOBr_Cl, k_HOBr_Br, k_HOBr_I, gb_tot ! [ARM]


    !
    REAL(dp), PARAMETER :: INV_AB = 1.0_dp / 0.6_dp ! Inv. mass accum coef
    REAL(dp), PARAMETER :: D_l    = 1.4e-5_dp       ! Amman et al, ACP, 2013
    !
    ! Henry's law
    H_X       = ( HENRY_K0(ind_HOBr) * CON_ATM_BAR )                         &
              * EXP( HENRY_CR(ind_HOBr) * ( 1.0_dp/TEMP - INV_T298 ) )
    !
    ! Thermal velocity [cm/s]
    M_X       = MW(ind_HOBr) * 1.0e-3_dp
    cavg      = SQRT( EIGHT_RSTARG_T / ( H%PI * M_X ) ) * 100.0_dp
    !
    ! Follow Roberts et al, (2014)
    C_Hp1     = MAX( MIN( C_Hp, 1.0e-6_dp ), 1.0e-9_dp )
    C_Hp2     = MAX( MIN( C_Hp, 1.0e-2_dp ), 1.0e-6_dp )
    C_Hp3     = MAX( MIN( C_Hp, 1.0e-2_dp ), 1.0e-6_dp ) ! [ARM], check this

    !
    ! Rates for each HOBr + {Cl-, Br-} rxn
    k_HOBr_Cl = 2.3e+10_dp * C_Clm     * C_Hp1  ! Liu & Margerum, EST, 2001
    k_HOBr_Br = 1.6e+10_dp * C_Brm     * C_Hp2  ! ??
    k_HOBr_I  = 1.6e+10_dp * C_Im     * C_Hp3    ! ?? [ARM], check this
    k_tot     = k_HOBr_Cl  + k_HOBr_Br + k_HOBr_I ! [ARM]
    !
    ! Compute reactive uptake coefficient [unitless], prevent div by zero
    ! l_r is diffusive length scale [cm];
    ! gb is Bulk reaction coefficient [unitless]
    gamma     = 0.0_dp
    branchCl = 0.0_dp
    branchBr = 0.0_dp
    branchI  = 0.0_dp
    IF ( k_tot > 0.0_dp ) THEN
       l_r    = SQRT( D_l / k_tot )
       gb_tot = FOUR_R_T * H_X * l_r * k_tot / cavg
       gb_tot = gb_tot * ReactoDiff_Corr( radius, l_r )
       gamma  = 1.0_dp / ( INV_AB + 1.0 / gb_tot )
       branchBr = k_HOBr_Br / k_tot
       branchCl = k_HOBr_Cl / k_tot
       branchI  = k_HOBr_I  / k_tot
    ENDIF
  END SUBROUTINE Gam_HOBr_Aer

  SUBROUTINE Gam_HOBr_Cld( H,         gamma,                           &
                           C_Hp, C_Clm, C_Brm, C_Im,  C_HSO3m, C_SO3m, &
                           branchBr, branchCl, branchI,                &
                           branchHSO3, branchSO3                    )
    ![ARM]
    ! Returns uptake probability for HOBr in clouds.
    !
    TYPE(HetState), INTENT(IN)  :: H        ! Hetchem species metadata
    REAL(dp),       INTENT(IN)  :: C_Hp          ! H+ concentration
    REAL(dp),       INTENT(IN)  :: C_Clm         ! Cl- concentration
    REAL(dp),       INTENT(IN)  :: C_Brm         ! Br- concentration
    REAL(dp),       INTENT(IN)  :: C_Im          ! I- concentration [ARM]
    REAL(dp),       INTENT(IN)  :: C_HSO3m        ! HSO3 concentration 
    REAL(dp),       INTENT(IN)  :: C_SO3m         ! SO3  concentration 


    REAL(dp),       INTENT(OUT) :: gamma         ! Uptake probability [1/s]
    REAL(dp),       INTENT(OUT) :: branchBr      ! HOBr + Br- branch ratio [1]
    REAL(dp),       INTENT(OUT) :: branchCl      ! HOBr + Cl- branch ratio [ARM]
    REAL(dp),       INTENT(OUT) :: branchI       ! HOBr + I- branch ratio [ARM]
    REAL(dp),       INTENT(OUT) :: branchHSO3    ! HOBr + HSO3 branch ratio [ARM]
    REAL(dp),       INTENT(OUT) :: branchSO3     ! HOBr + SO3  branch ratio [ARM]

    REAL(dp) :: gd,   M_X,  cavg,  H_X,   gb_tot
    REAL(dp) :: ybr2, l_r,  C_Hp1, C_Hp2, C_Hp3, Br_over_Cl ! [ARM]
    REAL(dp) :: k_HOBr_Br, k_HOBr_Cl, k_HOBr_I, k_HOBr_HSO3,k_HOBr_SO3, k_tot
    !
    REAL(dp), PARAMETER :: INV_AB = 1.0_dp / 0.6_dp ! Inv. mass accum coef
    REAL(dp), PARAMETER :: D_l    = 1.4e-5_dp       ! Amman et al, ACP, 2013
    !
    ! Henry's law
    H_X    = ( HENRY_K0(ind_HOBr) * CON_ATM_BAR )                            &
           * EXP( HENRY_CR(ind_HOBr) * ( 1.0_dp/TEMP - INV_T298 ) )
    !
    ! Thermal velocity [cm/s]
    M_X    = MW(ind_HOBr) * 1.0e-3_dp
    cavg   = SQRT( EIGHT_RSTARG_T / ( H%PI * M_X ) ) * 100.0_dp
    !
    ! Follow Roberts et al, (2014)
    C_Hp1  = MIN( H%H_conc_lCl, 1.0e-6_dp )
    C_Hp2  = MIN( H%H_conc_lCl, 1.0e-2_dp )
    C_Hp3  = MIN( H%H_conc_lCl, 1.0e-2_dp ) ! [ARM], check this
    C_Hp1  = MAX( C_Hp1,        1.0e-9_dp )
    C_Hp2  = MAX( C_Hp2,        1.0e-6_dp )
    C_Hp3  = MAX( C_Hp3,        1.0e-6_dp ) ! [ARM], check this
    !
    ! Rates for each HOBr + {Cl-, Br-, I-,HSO3-, HSO3--} rxn
    k_HOBr_Cl     = 2.3e+10_dp * H%Cl_conc_Cld * C_Hp1  ! Liu & Margerum, EST, 2001
    k_HOBr_Br     = 1.6e+10_dp * H%Br_conc_Cld * C_Hp2  ! Roberts et al, (2014)
    k_HOBr_I      = 1.6e+10_dp * H%I_conc_Cld * C_Hp3   ! Lower Est. compared to Br
    k_HOBr_HSO3   = 2.6e+7_dp  * H%HSO3_aq ! Liu and Abbatt, GRL, 2020
    k_HOBr_SO3    = 5.0e+9_dp  * H%SO3_aq  ! Troy & Margerum, Inorg. Chem., 1991
    !
    ! Total rate
    k_tot  = k_HOBr_Cl + k_HOBr_Br +  k_HOBr_I + k_HOBr_HSO3 + k_HOBr_SO3 ! [ARM]
    !
    ! Compue reactive uptake coefficient [unitless], prevent div by zero
    ! l_r is diffusive length scale [cm];
    ! gb is Bulk reaction coefficient [unitless]
    gamma  = 0.0_dp
    branchCl = 0.0_dp
    branchBr = 0.0_dp
    branchI  = 0.0_dp
    branchHSO3 = 0.0_dp
    branchSO3 = 0.0_dp
    IF ( k_tot > 0.0_dp ) THEN
       l_r    = SQRT( D_l / k_tot )
       gb_tot = FOUR_R_T * H_X * l_r * k_tot / cavg
       gb_tot = gb_tot * ReactoDiff_Corr( H%rLiq, l_r )
       gamma  = 1.0_dp / ( INV_AB + 1.0 / gb_tot )
       branchBr = k_HOBr_Br / k_tot
       branchCl = k_HOBr_Cl / k_tot
       branchI  = k_HOBr_I / k_tot
       branchHSO3 = k_HOBr_HSO3 / k_tot
       branchSO3 = k_HOBr_SO3 / k_tot

    ENDIF
  END SUBROUTINE Gam_HOBr_Cld

  SUBROUTINE Gam_HOBr_Ice( H, gamma, branch_HCl, branch_HBr )
    !
    ! Calculates total reactive uptake coefficient for
    ! HOBr + HCl and HOBr + HBr in ice clouds.
    !
    TYPE(HetState), INTENT(IN)  :: H              ! Hetchem State
    REAL(dp),       INTENT(OUT) :: gamma          ! Total rxn prob [1]
    REAL(dp),       INTENT(OUT) :: branch_HCl     ! HCl branch ratio
    REAL(dp),       INTENT(OUT) :: branch_HBr     ! HBr branch ratio
    !
    REAL(dp) :: gamma_HCl, gamma_HBr              ! local vars
    !
    ! Overall uptake prob. of  HOBr+HCl and HOBr+HBr together
    gamma_HCl = H%HCl_theta * 0.25_dp
    gamma_HBr = H%HBr_theta * 4.8e-4_dp * EXP( 1240.0_dp / TEMP )
    gamma     = gamma_HCl + gamma_HBr
    !
    ! Branching ratios HCl/total and HBr/total
    branch_HCl = 0.0_dp
    branch_HBr = 0.0_dp
    IF ( gamma > 0.0_dp ) THEN
       branch_HCl = gamma_HCl / gamma
       branch_HBr = gamma_HBr / gamma
    ENDIF
  END SUBROUTINE Gam_HOBr_Ice

  FUNCTION HOBrUptkByHBr( H ) RESULT( k )
    !
    ! Computes the uptake rate [1/s] for the HOBr + HBr reaction
    ! in the stratosphere and in tropospheric clouds.
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
    !
    REAL(dp) :: brIce, gammaIce, dummy
    REAL(dp) :: branchLiq, gammaLiq         
    REAL(dp) :: branchBr, branchCl, branchI, branchHSO3, branchSO3
    REAL(dp) :: srMw
    !
    k        = 0.0_dp
    brIce    = 0.0_dp
    branchLiq    = 0.0_dp
    gammaIce = 0.0_dp
    gammaLiq = 0.0_dp
    srMw     = SR_MW(ind_HOBr)
    !
    IF ( H%stratBox ) THEN
       !
       ! Uptake on tropospheric (origin) sulfate in stratosphere
       gammaLiq = 0.25_dp
       k = k + Ars_L1k( H%xArea(SUL), H%xRadi(SUL), gammaLiq, srMw )
       !
       ! Uptake on strat sulfate liquid aerosol
       k = k + H%xArea(SLA) * H%KHETI_SLA(HOBr_plus_HBr)
       !
       ! Uptake on irregular ice cloud
       gammaIce = 0.3_dp
       IF ( H%natSurface ) gammaIce = 0.001_dp
       k = k + Ars_L1k( H%xArea(IIC), H%xRadi(IIC), gammaIce, srMw )
       !
    ELSE
       !
       ! HOBr + HBr rxn probability in tropospheric liquid cloud
       CALL Gam_HOBr_Cld(                                      &
             H, gammaLiq,                                       &
             H%H_conc_lCl, H%Cl_conc_Cld, H%Br_conc_Cld,        &
             H%I_conc_Cld, H%HSO3_aq, H%SO3_aq,                 &
             branchBr, branchCl, branchI, branchHSO3, branchSO3)       !
       ! Branching ratio for liquid path of HOBr + HBr
       branchLiq = branchBr * H%frac_Br_CldG
       !
       ! Overall probability of HOBr uptake and
       ! ice-path branching ratio for HOBr + HBr
       CALL Gam_HOBr_Ice( H, gammaIce, dummy, brIce )
       !
       ! Compute overall HOBr removal rate in cloud
       k = k + CloudHet( H, srMw, gammaLiq, gammaIce, branchLiq, brIce )
       !
    ENDIF

    ! Assume HOBr is limiting, so update the removal rate accordingly
    k = kIIR1Ltd( C(ind_HOBr), C(ind_HBr), k )
  END FUNCTION HOBrUptkByHBr


  FUNCTION HOBrUptkByHI( H ) RESULT( k )
    !
    ! Computes the uptake rate [1/s] for the HOBr + HBr reaction
    ! in the stratosphere and in tropospheric clouds.
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
    !
    REAL(dp) :: brIce, gammaIce, dummy
    REAL(dp) :: branchLiq, gammaLiq         
    REAL(dp) :: branchBr, branchCl, branchI, branchHSO3, branchSO3
    REAL(dp) :: srMw
    !
    k        = 0.0_dp
    brIce    = 0.0_dp
    branchLiq    = 0.0_dp
    gammaIce = 0.0_dp
    gammaLiq = 0.0_dp
    srMw     = SR_MW(ind_HOBr)
    !
    IF ( H%stratBox ) THEN
       !
       ! Uptake on tropospheric (origin) sulfate in stratosphere
       gammaLiq = 0.25_dp !same as HOBr + HBr
       k = k + Ars_L1k( H%xArea(SUL), H%xRadi(SUL), gammaLiq, srMw )
       !
       ! Uptake on strat sulfate liquid aerosol
       k = k + H%xArea(SLA) * H%KHETI_SLA(HOBr_plus_HBr)
       !
       ! Uptake on irregular ice cloud
       gammaIce = 0.3_dp ! same as HOBr + HBr
       IF ( H%natSurface ) gammaIce = 0.001_dp
       k = k + Ars_L1k( H%xArea(IIC), H%xRadi(IIC), gammaIce, srMw )
       !
    ELSE
       !
       ! HOBr + HI rxn probability in tropospheric liquid cloud
       CALL Gam_HOBr_Cld(                                      &
             H, gammaLiq,                                       &
             H%H_conc_lCl, H%Cl_conc_Cld, H%Br_conc_Cld,        &
             H%I_conc_Cld, H%HSO3_aq, H%SO3_aq,                 &
             branchBr, branchCl, branchI, branchHSO3, branchSO3)       !
       ! Branching ratio for liquid path of HOBr + HBr
       branchLiq = branchI * H%frac_I_CldG
       !
       ! Overall probability of HOBr uptake and
       ! ice-path branching ratio for HOBr + HBr
       CALL Gam_HOBr_Ice( H, gammaIce, dummy, brIce )
       !
       ! Compute overall HOBr removal rate in cloud
       k = k + CloudHet( H, srMw, gammaLiq, gammaIce, branchLiq, brIce )
       !
    ENDIF

    ! Assume HOBr is limiting, so update the removal rate accordingly
    k = kIIR1Ltd( C(ind_HOBr), C(ind_HI), k )
  END FUNCTION HOBrUptkByHI


  FUNCTION HOBrUptkByHCl( H ) RESULT( k )
    !
    ! Computes the uptake rate [1/s] for the HOBr + HCl reaction
    ! which only occurs in the stratosphere.
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
    !

    REAL(dp) :: brIce, gammaIce, dummy
    REAL(dp) :: area, branchLiq, gammaLiq,    gammaAer      
    REAL(dp) :: branchBr, branchCl, branchI, branchHSO3, branchSO3
    REAL(dp) :: srMw

    !
    k        = 0.0_dp
    brIce    = 0.0_dp
    branchLiq    = 0.0_dp
    gammaIce = 0.0_dp
    gammaLiq = 0.0_dp
    srMw     = SR_MW(ind_HOBr)
    !
    IF ( H%stratBox ) THEN
       !
       ! Uptake on tropospheric (origin) sulfate in stratosphere
       gammaLiq = 0.2_dp
       k = k + Ars_L1k( H%xArea(SUL), H%xRadi(SUL), gammaLiq, srMw )
       !
       ! Uptake on strat sulfate liquid aerosol
       k = k + H%xArea(SLA) * H%KHETI_SLA(HOBr_plus_HCl)
       !
       ! Uptake on irregular ice cloud
       gammaIce = 0.3_dp
       IF ( H%natSurface ) gammaIce = 0.1_dp
       k = k + Ars_L1k( H%xArea(IIC), H%xRadi(IIC), gammaIce, srMw )
       !
    ELSE
       !
       ! HOBr + Cl rxn probability in tropospheric liquid cloud
       CALL Gam_HOBr_Cld(                                       &
             H, gammaLiq,                                       &
             H%H_conc_lCl, H%Cl_conc_Cld, H%Br_conc_Cld,        &
             H%I_conc_Cld, H%HSO3_aq, H%SO3_aq,                 &
             branchBr, branchCl, branchI, branchHSO3, branchSO3)  
       ! Branching ratio for liquid path of HOBr + HCl
       branchLiq = branchCl * H%frac_Cl_CldG   !HOBruptbyHCl frac_Cl...................
       !
       ! Overall probability of HOBr uptake and
       ! ice-path branching ratio for HOBr + HCl
       CALL Gam_HOBr_Ice( H, gammaIce, brIce, dummy )
       !
       ! Compute overall HOBr removal rate in cloud
       k = k + CloudHet( H, srMw, gammaLiq, gammaIce, branchLiq, brIce )
       !
    ENDIF

    ! Assume HOBr is limiting, so update the removal rate accordingly
    k = kIIR1Ltd( C(ind_HOBr), C(ind_HCl), k )
  END FUNCTION HOBrUptkByHCl

  FUNCTION HOBrUptkByBrSALA( H ) RESULT( k )
    !
    ! Computes the uptake rate [1/s] for the HOBr + BrSALA reaction.
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
    !

    REAL(dp) :: brIce, gammaIce, dummy
    REAL(dp) :: area, branchLiq, gammaLiq,    gammaAer      
    REAL(dp) :: branchBr, branchCl, branchI, branchHSO3, branchSO3
    REAL(dp) :: srMw

    !
    k        = 0.0_dp
    branchLiq    = 0.0_dp
    gammaAer = 0.0_dp
    gammaLiq = 0.0_dp
    srMw     = SR_MW(ind_HOBr)
    !
    IF (  .not. H%stratBox ) THEN
       !
       ! HOBr + HBr rxn probability in tropospheric liquid cloud
       CALL Gam_HOBr_Cld(                                       &
             H, gammaLiq,                                       &
             H%H_conc_lCl, H%Cl_conc_Cld, H%Br_conc_Cld,        &
             H%I_conc_Cld, H%HSO3_aq, H%SO3_aq,                 &
             branchBr, branchCl, branchI, branchHSO3, branchSO3)  
       !
       ! Branching ratio for liquid path of HOBr + BrSALA in cloud
       branchLiq = branchBr * H%frac_Br_CldA  !HOBruptbyBrSALA frac_Br CldA..............
       !
       ! Compute overall HOBr removal rate in cloud
       k = k + CloudHet( H, srMw, gammaLiq, 0.0_dp, branchLiq, 0.0_dp )
       !
    ENDIF
    !
    ! Now consider HOBr uptake by acidic BrSALA in clear-sky
    IF ( H%SSA_is_Acid ) THEN
       !
       ! Uptake probability [1]
       CALL Gam_HOBr_Aer( H, gammaAer, H%aClRadi, H%H_conc_SSA, &
                   H%Cl_conc_SSA, H%Br_conc_SSA, H%I_conc_SSA, &
                   branchBr, branchCl, branchI )
       ! Uptake rate [1/s]
       area = H%ClearFr * H%aClArea * H%f_Acid_SSA
       k    = k + Ars_L1K( area, H%aClRadi, gammaAer, srMw ) * branchBr
    ENDIF

    ! Assume HOBr is limiting, so update the removal rate accordingly
    k = kIIR1Ltd( C(ind_HOBr), C(ind_BrSALA), k )
  END FUNCTION HOBrUptkByBrSALA

  FUNCTION HOBrUptkByBrSALC( H ) RESULT( k )
    !
    ! Computes the uptake rate [1/s] for the HOBr + BrSALC reaction.
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
    !
    REAL(dp) :: brIce, gammaIce, dummy
    REAL(dp) :: area, branchLiq, gammaLiq,    gammaAer      
    REAL(dp) :: branchBr, branchCl, branchI, branchHSO3, branchSO3
    REAL(dp) :: srMw
    !
    k        = 0.0_dp
    branchLiq    = 0.0_dp
    gammaAer = 0.0_dp
    gammaLiq = 0.0_dp
    srMw     = SR_MW(ind_HOBr)
    !
    IF ( .not. H%stratBox ) THEN
       !
       ! HOBr + HBr rxn probability in tropospheric liquid cloud
       CALL Gam_HOBr_Cld(                                       &
             H, gammaLiq,                                       &
             H%H_conc_lCl, H%Cl_conc_Cld, H%Br_conc_Cld,        &
             H%I_conc_Cld, H%HSO3_aq, H%SO3_aq,                 &
             branchBr, branchCl, branchI, branchHSO3, branchSO3)  
       !
       ! Branching ratio for liquid path of HOBr + BrSALC in cloud
       branchLiq = branchBr * H%frac_Br_CldC !HOBruptbyBrSALA frac_Br CldC..............
       !
       ! Compute overall HOBr removal rate in cloud
       k = k + CloudHet( H, srMw, gammaLiq, 0.0_dp, branchLiq, 0.0_dp )
       !
    ENDIF
    !
    ! Now consider HOBr uptake by acidic BrSALC in clear-sky
    IF ( H%SSC_is_Acid ) THEN
       !
       ! Uptake probability [1]
       CALL Gam_HOBr_Aer( H, gammaAer, H%xRadi(SSC), H%H_conc_SSC, &
                   H%Cl_conc_SSC, H%Br_conc_SSC, H%I_conc_SSC, &
                   branchBr, branchCl, branchI )
       !
       ! Uptake rate [1/s]
       area = H%ClearFr * H%xArea(SSC) * H%f_Acid_SSC
       k    = k + Ars_L1K( area, H%xRadi(SSC), gammaAer, srMw ) * branchBr
    ENDIF

    ! Assume HOBr is limiting, so update the removal rate accordingly
    k = kIIR1Ltd( C(ind_HOBr), C(ind_BrSALC), k )
  END FUNCTION HOBrUptkByBrSALC

  FUNCTION HOBrUptkBySALACL( H ) RESULT( k )
    !
    ! Computes the uptake rate [1/s] for the HOBr + SALACL = BrCl reaction.
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
    !
    REAL(dp) :: brIce, gammaIce, dummy
    REAL(dp) :: area, branchLiq, gammaLiq,    gammaAer      
    REAL(dp) :: branchBr, branchCl, branchI, branchHSO3, branchSO3
    REAL(dp) :: srMw
    !
    k        = 0.0_dp
    branchLiq    = 0.0_dp
    gammaAer = 0.0_dp
    gammaLiq = 0.0_dp
    srMw     = SR_MW(ind_HOBr)
    !
    IF ( .not. H%stratBox ) THEN
       !
       ! HOBr + Cl rxn probability in tropospheric liquid cloud
       CALL Gam_HOBr_Cld(                                       &
             H, gammaLiq,                                       &
             H%H_conc_lCl, H%Cl_conc_Cld, H%Br_conc_Cld,        &
             H%I_conc_Cld, H%HSO3_aq, H%SO3_aq,                 &
             branchBr, branchCl, branchI, branchHSO3, branchSO3)  
       !
       ! Branching ratio for liquid path of HOBr + SALACL in cloud
       branchLiq = branchCl * H%frac_Cl_CldA !HOBruptbySALACl frac_Cl CldA..............       
       ! Compute overall HOBr removal rate in cloud
       k = k + CloudHet( H, srMw, gammaLiq, 0.0_dp, branchLiq, 0.0_dp )
       !
    ENDIF
    !
    ! Now consider HOBr uptake by acidic SALACL in clear-sky
    IF ( H%SSA_is_Acid ) THEN
       !
       ! Uptake probability [1]
       CALL Gam_HOBr_Aer( H, gammaAer, H%aClRadi, H%H_conc_SSA, &
                   H%Cl_conc_SSA, H%Br_conc_SSA, H%I_conc_SSA, &
                   branchBr, branchCl, branchI )
       ! Uptake rate [1/s]
       area = H%ClearFr * H%aClArea * H%f_Acid_SSA
       k    = k + Ars_L1K( area, H%aClRadi, gammaAer, srMw ) * branchCl
    ENDIF

    ! Assume HOBr is limiting, so update the removal rate accordingly
    k = kIIR1Ltd( C(ind_HOBr), C(ind_SALACL), k )
  END FUNCTION HOBrUptkBySALACL

  FUNCTION HOBrUptkBySALCCL( H ) RESULT( k )
    !
    ! Computes the uptake rate [1/s] for the HOBr + SALCCL reaction.
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
    !
    REAL(dp) :: brIce, gammaIce, dummy
    REAL(dp) :: area, branchLiq, gammaLiq,    gammaAer      
    REAL(dp) :: branchBr, branchCl, branchI, branchHSO3, branchSO3
    REAL(dp) :: srMw
    !
    k        = 0.0_dp
    branchLiq    = 0.0_dp
    gammaAer = 0.0_dp
    gammaLiq = 0.0_dp
    srMw     = SR_MW(ind_HOBr)
    !
    IF ( .not. H%stratBox  ) THEN
       !
       ! HOBr + HBr rxn probability in tropospheric liquid cloud
       CALL Gam_HOBr_Cld(                                       &
             H, gammaLiq,                                       &
             H%H_conc_lCl, H%Cl_conc_Cld, H%Br_conc_Cld,        &
             H%I_conc_Cld, H%HSO3_aq, H%SO3_aq,                 &
             branchBr, branchCl, branchI, branchHSO3, branchSO3)  
       branchLiq = branchCl * H%frac_Cl_CldC !HOBruptbySALCCl frac_Cl CldC..............           
       ! Compute overall HOBr removal rate in cloud
       k = k + CloudHet( H, srMw, gammaLiq, 0.0_dp, branchLiq, 0.0_dp )
       !
    ENDIF
    !
    ! Now consider HOBr uptake by acidic SALCCL in clear-sky
    IF ( H%SSC_is_Acid ) THEN
       !
       ! Uptake probability [1]
       ! Uptake probability [1]
       CALL Gam_HOBr_Aer( H, gammaAer, H%xRadi(SSC), H%H_conc_SSC, &
                   H%Cl_conc_SSC, H%Br_conc_SSC, H%I_conc_SSC, &
                   branchBr, branchCl, branchI )
       ! Uptake rate [1/s]
       area = H%ClearFr * H%xArea(SSC) * H%f_Acid_SSC
       k    = k + Ars_L1K( area, H%xRadi(SSC), gammaAer, srMw ) * branchCl
    ENDIF

    ! Assume HOBr is limiting, so update the removal rate accordingly
    k = kIIR1Ltd( C(ind_HOBr), C(ind_SALCCL), k )
  END FUNCTION HOBrUptkBySALCCL







  FUNCTION HOBrUptkByAERIA( H ) RESULT( k )
    !
    ! Computes the uptake rate [1/s] for the HOBr + AERIA = IBr reaction.
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
    !
    REAL(dp) :: brIce, gammaIce, dummy
    REAL(dp) :: area, branchLiq, gammaLiq,    gammaAer      
    REAL(dp) :: branchBr, branchCl, branchI, branchHSO3, branchSO3
    REAL(dp) :: srMw
    !
    k        = 0.0_dp
    branchLiq    = 0.0_dp
    gammaAer = 0.0_dp
    gammaLiq = 0.0_dp
    srMw     = SR_MW(ind_HOBr)
    !
    IF (  .not. H%stratBox ) THEN
       !
       ! HOBr + HBr rxn probability in tropospheric liquid cloud
       CALL Gam_HOBr_Cld(                                       &
             H, gammaLiq,                                       &
             H%H_conc_lCl, H%Cl_conc_Cld, H%Br_conc_Cld,        &
             H%I_conc_Cld, H%HSO3_aq, H%SO3_aq,                 &
             branchBr, branchCl, branchI, branchHSO3, branchSO3)  
       !
       branchLiq = branchI * H%frac_I_CldA !HOBruptbyAERIA frac_I CldA..............       
       ! Compute overall HOBr removal rate in cloud
       k = k + CloudHet( H, srMw, gammaLiq, 0.0_dp, branchLiq, 0.0_dp )
       !
    ENDIF
    !
    ! Now consider HOBr uptake by acidic AERIA in clear-sky
    IF ( H%SSA_is_Acid ) THEN
       !
       ! Uptake probability [1]
       CALL Gam_HOBr_Aer( H, gammaAer, H%aClRadi, H%H_conc_SSA, &
                   H%Cl_conc_SSA, H%Br_conc_SSA, H%I_conc_SSA, &
                   branchBr, branchCl, branchI )
       ! Uptake rate [1/s]
       area = H%ClearFr * H%aClArea * H%f_Acid_SSA 
       k    = k + Ars_L1K( area, H%aClRadi, gammaAer, srMw ) * branchI   
    ENDIF

    ! Assume HOBr is limiting, so update the removal rate accordingly
    k = kIIR1Ltd( C(ind_HOBr), C(ind_AERIA), k )
  END FUNCTION HOBrUptkByAERIA

  FUNCTION HOBrUptkByAERIC( H ) RESULT( k )
    !
    ! Computes the uptake rate [1/s] for the HOBr + AERIC reaction.
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
    !
    REAL(dp) :: brIce, gammaIce, dummy
    REAL(dp) :: area, branchLiq, gammaLiq,    gammaAer      
    REAL(dp) :: branchBr, branchCl, branchI, branchHSO3, branchSO3
    REAL(dp) :: srMw
    !
    k        = 0.0_dp
    branchLiq    = 0.0_dp
    gammaAer = 0.0_dp
    gammaLiq = 0.0_dp
    srMw     = SR_MW(ind_HOBr)
    !
    IF ( .not. H%stratBox ) THEN
       !
       ! HOBr + I rxn probability in tropospheric liquid cloud
       CALL Gam_HOBr_Cld(                                       &
             H, gammaLiq,                                       &
             H%H_conc_lCl, H%Cl_conc_Cld, H%Br_conc_Cld,        &
             H%I_conc_Cld, H%HSO3_aq, H%SO3_aq,                 &
             branchBr, branchCl, branchI, branchHSO3, branchSO3)  
       !
       branchLiq = branchI * H%frac_I_CldC !HOBruptbyAERIC frac_I CldC......................
       !
       ! Compute overall HOBr removal rate in cloud
       k = k + CloudHet( H, srMw, gammaLiq, 0.0_dp, branchLiq, 0.0_dp )
       !
    ENDIF
    !
    ! Now consider HOBr uptake by acidic AERIC in clear-sky
    IF ( H%SSC_is_Acid ) THEN
       !
       ! Uptake probability [1]
       CALL Gam_HOBr_Aer( H, gammaAer, H%xRadi(SSC), H%H_conc_SSC, &
                   H%Cl_conc_SSC, H%Br_conc_SSC, H%I_conc_SSC, &
                   branchBr, branchCl, branchI )
       ! Uptake rate [1/s]
       area = H%ClearFr * H%xArea(SSC) * H%f_Acid_SSC
       k    = k + Ars_L1K( area, H%xRadi(SSC), gammaAer, srMw ) * branchI
    ENDIF

    ! Assume HOBr is limiting, so update the removal rate accordingly
    k = kIIR1Ltd( C(ind_HOBr), C(ind_AERIC), k )
  END FUNCTION HOBrUptkByAERIC


  FUNCTION HOBrUptkByHSO3m( H ) RESULT( k )
    !
    ! Computes the uptake rate [1/s] for the HOBr + HSO3(-) reaction.
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
    !
    REAL(dp) :: branchLiq,   gammaLiq     
    REAL(dp) :: branchBr, branchCl, branchI, branchHSO3, branchSO3
    REAL(dp) :: srMw

    !
    k        = 0.0_dp
    branchLiq    = 0.0_dp
    gammaLiq = 0.0_dp
    srMw     = SR_MW(ind_HOBr)
    !
    IF ( .not. H%stratBox ) THEN
       !
       ! HOBr + HBr rxn probability in tropospheric liquid cloud
       CALL Gam_HOBr_Cld(                                       &
             H, gammaLiq,                                       &
             H%H_conc_lCl, H%Cl_conc_Cld, H%Br_conc_Cld,        &
             H%I_conc_Cld, H%HSO3_aq, H%SO3_aq,                 &
             branchBr, branchCl, branchI, branchHSO3, branchSO3)  
       !
       ! Branching ratio for liquid path of HOBr + HSO3- in cloud
       branchLiq = branchHSO3 * H%frac_HSO3_aq
       !
       ! Compute overall HOBr removal rate in cloud
       k = k + CloudHet( H, srMw, gammaLiq, 0.0_dp, branchLiq, 0.0_dp )
       !
    ENDIF

    ! Assume HOBr is limiting, so update the removal rate accordingly
    k = kIIR1Ltd( C(ind_HOBr), C(ind_SO2), k )
  END FUNCTION HOBrUptkByHSO3m

  FUNCTION HOBrUptkBySO3mm( H ) RESULT( k )
    !
    ! Computes the uptake rate [1/s] for the HOBr + HSO3(-) reaction.
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
    !
    REAL(dp) :: branchLiq,   gammaLiq     
    REAL(dp) :: branchBr, branchCl, branchI, branchHSO3, branchSO3
    REAL(dp) :: srMw
    !
    k    = 0.0_dp
    branchLiq    = 0.0_dp
    gammaLiq = 0.0_dp
    srMw = SR_MW(ind_HOBr)
    !
    IF ( .not. H%stratBox ) THEN
       !
       ! HOBr + HBr rxn probability in tropospheric liquid cloud
       CALL Gam_HOBr_Cld(                                       &
             H, gammaLiq,                                       &
             H%H_conc_lCl, H%Cl_conc_Cld, H%Br_conc_Cld,        &
             H%I_conc_Cld, H%HSO3_aq, H%SO3_aq,                 &
             branchBr, branchCl, branchI, branchHSO3, branchSO3)  
       !
       ! Branching ratio for liquid path of HOBr + SO3-- in cloud
       branchLiq = branchSO3 * H%frac_SO3_aq
       !
       ! Compute overall HOBr removal rate in cloud
       k = k + CloudHet( H, srMw, gammaLiq, 0.0_dp, branchLiq, 0.0_dp )
       !
    ENDIF

    ! Assume HOBr is limiting, so update the removal rate accordingly
    k = kIIR1Ltd( C(ind_HOBr), C(ind_SO2), k )

  END FUNCTION HOBrUptkBySO3mm

  !=========================================================================
  ! Hetchem rate-law functions for HOCl
  !=========================================================================

  SUBROUTINE Gam_HOCl_AER( H,  gamma, radius, C_Hp, C_Clm, C_Brm, C_Im,  &
                           branchBr, branchCl, branchI                  )

    !
    ! Calculates reactive uptake coefficients [1] for the reactions
    ! HOCl + SALACL and HOCl + SALCCL.
    !
    TYPE(HetState), INTENT(IN)  :: H             ! Hetchem State
    REAL(dp),       INTENT(IN)  :: radius        ! Aerosol radius
    REAL(dp),       INTENT(IN)  :: C_Hp          ! H+ concentration
    REAL(dp),       INTENT(IN)  :: C_Clm         ! Cl- concentration
    REAL(dp),       INTENT(IN)  :: C_Brm         ! Br- concentration
    REAL(dp),       INTENT(IN)  :: C_Im          ! I- concentration [ARM]
    REAL(dp),       INTENT(OUT) :: gamma         ! Uptake probability [1/s]
    REAL(dp),       INTENT(OUT) :: branchBr      ! HOCl + Br- branch ratio [1]
    REAL(dp),       INTENT(OUT) :: branchCl      ! HOCl + Cl- branch ratio [ARM]
    REAL(dp),       INTENT(OUT) :: branchI       ! HOCl + I- branch ratio [ARM]
    !
    REAL(dp), PARAMETER :: INV_AB = 1.0_dp / 0.8_dp ! 1/mass accum coeff
    REAL(dp), PARAMETER :: D_l    = 2.0e-5_dp       ! Liq phase diffusion coeff
!    REAL(dp), PARAMETER :: K_TER  = 1.5e+4_dp       ! Units: M-1 s-1
    !
    REAL(dp) :: M_X,   cavg,      H_X
    REAL(dp) :: l_r,   C_Hp1,     C_Hp2, C_Hp3
    REAL(dp) :: k_tot, k_HOCl_Cl, k_HOCl_Br, k_HOCl_I, gb_tot ! [ARM]


    !
    gamma = 0.0_dp
    !
    ! If C_Clm is zero, gamma is zero!
    IF ( .not. C_Clm > 0.0_dp ) RETURN
    !
    ! Thermal velocity (cm/s)
    M_X   = MW(ind_HOCl) * 1.0e-3_dp
    cavg  = SQRT( EIGHT_RSTARG_T / ( H%PI * M_X ) ) * 100.0_dp
    !
    ! Henry's law
    H_X   = ( HENRY_K0(ind_HOCl) * CON_ATM_BAR )                             &
          * EXP( HENRY_CR(ind_HOCl) * ( INV_TEMP - INV_T298 ) )

    ! Follow Roberts et al, (2014) assuming same pH-dependence for HOCl as HOBr
    C_Hp1     = MAX( MIN( C_Hp, 1.0e-6_dp ), 1.0e-9_dp )
    C_Hp2     = MAX( MIN( C_Hp, 1.0e-2_dp ), 1.0e-6_dp )
    C_Hp3     = MAX( MIN( C_Hp, 1.0e-2_dp ), 1.0e-6_dp ) ![ARM]

    !
    ! Rates for each HOBr + {Cl-, Br-} rxn
    k_HOCl_Cl = 2.8e+4_dp  * C_Clm     * C_Hp1  ! [Nagy et al., 1988]
    k_HOCl_Br = 1.32e+6_dp * C_Brm     * C_Hp2  ! [Kumar and Margerum, 1987]
    k_HOCl_I  = 1.32e+6_dp * C_Im      * C_Hp3  ! ! Lower Est. compared to Br
    k_tot     = k_HOCl_Cl  + k_HOCl_Br + k_HOCl_I

    ! l_r is diffusive length scale [cm];
    ! gb is Bulk reaction coefficient [unitless]
    gamma     = 0.0_dp
    branchCl = 0.0_dp
    branchBr = 0.0_dp
    branchI  = 0.0_dp
    IF ( k_tot > 0.0_dp ) THEN
!    l_r   = SQRT( D_l / ( K_TER * C_Hp * C_Cl ) )
       l_r    = SQRT( D_l / k_tot )
!    gb    = FOUR_R_T * H_X * l_r * K_TER * C_Hp * C_Cl / cavg
!    gb    = gb * ReactoDiff_Corr( radius, l_r )
       gb_tot = FOUR_R_T * H_X * l_r * k_tot / cavg
       gb_tot = gb_tot * ReactoDiff_Corr( radius, l_r )
       gamma  = 1.0_dp / ( INV_AB + 1.0 / gb_tot )
       branchBr = k_HOCl_Br / k_tot
       branchCl = k_HOCl_Cl / k_tot
       branchI  = k_HOCl_I / k_tot
    ENDIF
    !
    ! Reactive uptake coefficient [1]
!    gamma = 1.0_dp / ( INV_AB  +  1.0_dp / gb )
  END SUBROUTINE Gam_HOCl_Aer

  SUBROUTINE Gam_HOCl_Cld( H,         gamma,                           &
                           C_Hp, C_Clm, C_Brm, C_Im,  C_HSO3m, C_SO3m, &
                           branchBr, branchCl, branchI,                &
                           branchHSO3, branchSO3                    )

    ! Computes the uptake coefficient [1] of HOCl + HSO3 and HOCl + SO3.
    ! Returns reaction rates of Cl and SO3 paths to compute branching ratios.
    !
    TYPE(HetState), INTENT(IN)  :: H        ! Hetchem species metadata
    REAL(dp),       INTENT(IN)  :: C_Hp          ! H+ concentration
    REAL(dp),       INTENT(IN)  :: C_Clm         ! Cl- concentration
    REAL(dp),       INTENT(IN)  :: C_Brm         ! Br- concentration
    REAL(dp),       INTENT(IN)  :: C_Im          ! I- concentration [ARM]
    REAL(dp),       INTENT(IN)  :: C_HSO3m        ! HSO3 concentration 
    REAL(dp),       INTENT(IN)  :: C_SO3m         ! SO3  concentration 


    REAL(dp),       INTENT(OUT) :: gamma         ! Uptake probability [1/s]
    REAL(dp),       INTENT(OUT) :: branchBr      ! HOCl + Br- branch ratio [1]
    REAL(dp),       INTENT(OUT) :: branchCl      ! HOCl + Cl- branch ratio [ARM]
    REAL(dp),       INTENT(OUT) :: branchI       ! HOCl + I- branch ratio [ARM]
    REAL(dp),       INTENT(OUT) :: branchHSO3    ! HOCl + HSO3 branch ratio [ARM]
    REAL(dp),       INTENT(OUT) :: branchSO3     ! HOCl + SO3  branch ratio [ARM]

    REAL(dp) :: gd,   M_X,  cavg,  H_X,   gb_tot
    REAL(dp) :: ybr2, l_r,  C_Hp1, C_Hp2, C_Hp3 
    REAL(dp) :: k_HOCl_Br, k_HOCl_Cl, k_HOCl_I, k_HOCl_HSO3, k_HOCl_SO3, k_tot
    !
    REAL(dp), PARAMETER :: INV_AB = 1.0_dp / 0.8_dp  ! 1/mass accom coeff
    REAL(dp), PARAMETER :: D_l    = 2.0e-5_dp        ! Liq diff phase coeff
    !
   ! Follow Roberts et al, (2014) assuming that it also applies to HOCl + X-
    C_Hp1  = MIN( H%H_conc_lCl, 1.0e-6_dp )
    C_Hp2  = MIN( H%H_conc_lCl, 1.0e-2_dp )
    C_Hp3  = MIN( H%H_conc_lCl, 1.0e-2_dp ) ![ARM]
    C_Hp1  = MAX( C_Hp1,        1.0e-9_dp )
    C_Hp2  = MAX( C_Hp2,        1.0e-6_dp )
    C_Hp3  = MAX( C_Hp3,        1.0e-6_dp ) ![ARM]
    !
    ! Reaction rates, Cl and SO3 paths [1/s]
    k_HOCl_Cl     = 1.5e+4_dp  * H%Cl_conc_Cld * C_Hp1
    k_HOCl_Br     = 1.32e+6_dp * H%Br_conc_Cld * C_Hp2 ![Kumar and Margerum, 1987]
    k_HOCl_I      = 1.32e+6_dp * H%I_conc_Cld * C_Hp3  ! Lower Est. compared to Br
    k_HOCl_HSO3   = 2.8e+5_dp  * H%HSO3_aq             ! [Liu and Abbatt, 2020]
    k_HOCl_SO3    = 7.6e+8_dp  * H%SO3_aq              ! [Fogelman et al., 1989]
    ! Total rate
    k_tot = k_HOCl_Cl + k_HOCl_Br + k_HOCl_I + k_HOCl_HSO3 + k_HOCl_SO3 ![ARM]

    !
    ! Compute reactive uptake coefficient [1] and branching ratio [1], Cl path
    ! but avoid division by zero
    gamma     = 0.0_dp
    branchCl = 0.0_dp
    branchBr = 0.0_dp
    branchI  = 0.0_dp
    branchHSO3 = 0.0_dp
    branchSO3 = 0.0_dp
    !
    IF ( k_tot > 0.0_dp ) THEN
       !
       ! thermal velocity (cm/s)
       M_X       = MW(ind_HOCl) * 1.0e-3_dp
       cavg      = SQRT( EIGHT_RSTARG_T / ( H%Pi * M_X ) ) * 100.0_dp
       !
       ! Henry's law
       H_X       = ( HENRY_K0(ind_HOCl) * CON_ATM_BAR )                      &
                 * EXP( HENRY_CR(ind_HOCl) * ( INV_TEMP - INV_T298 ) )
       !
       l_r       = SQRT( D_l / k_tot )
       gb_tot    = FOUR_R_T * H_X * l_r * k_tot / cavg
       gb_tot    = gb_tot * ReactoDiff_Corr( H%rLiq, l_r )
       !
       gamma     = 1.0_dp / ( INV_AB + 1.0_dp / gb_tot )
       branchBr = k_HOCl_Br / k_tot
       branchCl = k_HOCl_Cl / k_tot
       branchI  = k_HOCl_I / k_tot
       branchHSO3 = k_HOCl_HSO3 / k_tot
       branchSO3 = k_HOCl_SO3 / k_tot
    ENDIF
  END SUBROUTINE Gam_HOCl_Cld


  FUNCTION HOClUptkByHCl( H ) RESULT( k )
    !
    ! Computes the uptake rate [1/s] for the HOCl + HBr reaction.
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
    !
    REAL(dp) :: brIce, gammaIce ! , dummy (if we add Gam_HOCl_ice
    REAL(dp) :: branchLiq, gammaLiq         
    REAL(dp) :: branchBr, branchCl, branchI, branchHSO3, branchSO3
    REAL(dp) :: srMw

    !
    k    = 0.0_dp
    srMw = SR_MW(ind_HOCl)
    brIce    = 0.0_dp
    branchLiq    = 0.0_dp
    gammaIce = 0.0_dp
    gammaLiq = 0.0_dp

    !
    IF ( H%stratBox ) THEN
       !
       ! HOCl + HBr on tropospheric sulfate in stratosphere
       gammaLiq = 0.8_dp
       k = k + Ars_L1K( H%xArea(SUL), H%xRadi(SUL), gammaLiq, srMw )
       !
       ! HOCl + HBr on stratopsheric liquid aerosol
       k = k + H%xArea(SLA) * H%KHETI_SLA(HOCl_plus_HCl)
       !
       ! HOCl + HBr on irregular ice cloud
       gammaIce = 0.2_dp                          ! Rxn prob, ice
       IF ( H%natSurface ) gammaIce = 0.1_dp      ! Rxn prob, NAT
       k = k + Ars_L1K( H%xArea(IIC), H%xRadi(IIC), gammaIce, srMw )

   ELSE

    ! HOCl + HCl uptake coeff [1] & branch ratio [1] in trop liquid cloud
       CALL Gam_HOCl_Cld(                                       & 
             H, gammaLiq,                                       &
             H%H_conc_lCl, H%Cl_conc_Cld, H%Br_conc_Cld,        &
             H%I_conc_Cld, H%HSO3_aq, H%SO3_aq,                 &
             branchBr, branchCl, branchI, branchHSO3, branchSO3)  
       branchLiq = branchCl * H%frac_Cl_CldG
    !
    ! HOCl + HCl uptake coeff [1] & branch ratio [1] in trop ice cloud
       gammaIce = 0.22_dp * H%HCl_theta
       brIce    = 1.0_dp
       k = k + CloudHet( H, srMw, gammaLiq, gammaIce, branchLiq, brIce )

    ENDIF
    
    ! Assume HOCl is limiting, so recompute reaction rate accordingly
    k = kIIR1Ltd( C(ind_HOCl), C(ind_HCl), k )
  END FUNCTION HOClUptkByHCl

  FUNCTION HOClUptkByHBr( H ) RESULT( k )
    !
    ! Computes the uptake rate [1/s] for the HOCl + HBr reaction.
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
    !
    REAL(dp) :: brIce, gammaIce ! , dummy (if we add Gam_HOCl_ice
    REAL(dp) :: branchLiq, gammaLiq         
    REAL(dp) :: branchBr, branchCl, branchI, branchHSO3, branchSO3
    REAL(dp) :: srMw
    !
    k    = 0.0_dp
    brIce    = 0.0_dp
    branchLiq    = 0.0_dp
    gammaIce = 0.0_dp
    gammaLiq = 0.0_dp
    srMw = SR_MW(ind_HOCl)
    !
    IF ( H%stratBox ) THEN
       !
       ! HOCl + HBr on tropospheric sulfate in stratosphere
       gammaLiq = 0.8_dp
       k = k + Ars_L1K( H%xArea(SUL), H%xRadi(SUL), gammaLiq, srMw )
       !
       ! HOCl + HBr on stratopsheric liquid aerosol
       k = k + H%xArea(SLA) * H%KHETI_SLA(HOCl_plus_HBr)
       !
       ! HOCl + HBr on irregular ice cloud (ice and NAT surface)
       gammaIce = 0.3_dp
       k = k + Ars_L1K( H%xArea(IIC), H%xRadi(IIC), gammaIce, srMw )
    ELSE
       ! HOCl + HBr uptake coeff [1] & branch ratio [1] in trop liquid cloud
       CALL Gam_HOCl_Cld(                                       &
             H, gammaLiq,                                       &
             H%H_conc_lCl, H%Cl_conc_Cld, H%Br_conc_Cld,        &
             H%I_conc_Cld, H%HSO3_aq, H%SO3_aq,                 &
             branchBr, branchCl, branchI, branchHSO3, branchSO3)  
       branchLiq = branchBr * H%frac_Br_CldG
       !
       ! HOCl + HCl uptake coeff [1] & branch ratio [1] in trop ice cloud
       ! Assume same uptake coeff for HBr
       gammaIce = 0.22_dp * H%HCl_theta
       brIce    = 1.0_dp
       !
       ! Compute overall HOCl + HCl uptake rate accounting for cloud fraction
       k = k + CloudHet( H, srMw, gammaLiq, gammaIce, branchLiq, brIce )

    ENDIF
    !
    ! Assume HOCl is limiting, so recompute reaction rate accordingly
    k = kIIR1Ltd( C(ind_HOCl), C(ind_HBr), k )

    ! Force to zero if HetRate flag is turned on
    IF ( H%TurnOffHetRates ) k = 0.0_dp

  END FUNCTION HOClUptkByHBr

  FUNCTION HOClUptkByHI( H ) RESULT( k )
    !
    ! Computes the uptake rate [1/s] for the HOCl + HBr reaction.
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
    !
    REAL(dp) :: brIce, gammaIce ! , dummy (if we add Gam_HOCl_ice
    REAL(dp) :: branchLiq, gammaLiq         
    REAL(dp) :: branchBr, branchCl, branchI, branchHSO3, branchSO3
    REAL(dp) :: srMw
    !
    k    = 0.0_dp
    brIce    = 0.0_dp
    branchLiq    = 0.0_dp
    gammaIce = 0.0_dp
    gammaLiq = 0.0_dp
    srMw = SR_MW(ind_HOCl)
    !
    IF ( H%stratBox ) THEN
       !
       ! HOCl + HI on tropospheric sulfate in stratosphere
       gammaLiq = 0.8_dp !same as HBr
       k = k + Ars_L1K( H%xArea(SUL), H%xRadi(SUL), gammaLiq, srMw )
       !
       ! HOCl + HI on stratopsheric liquid aerosol (same as HBr)
       k = k + H%xArea(SLA) * H%KHETI_SLA(HOCl_plus_HBr)
       !
       ! HOCl + HI on irregular ice cloud (ice and NAT surface) (same as HBr)
       gammaIce = 0.3_dp
       k = k + Ars_L1K( H%xArea(IIC), H%xRadi(IIC), gammaIce, srMw )
    ELSE
       ! HOCl + HI uptake coeff [1] & branch ratio [1] in trop liquid cloud
       CALL Gam_HOCl_Cld(                                       &
             H, gammaLiq,                                       &
             H%H_conc_lCl, H%Cl_conc_Cld, H%Br_conc_Cld,        &
             H%I_conc_Cld, H%HSO3_aq, H%SO3_aq,                 &
             branchBr, branchCl, branchI, branchHSO3, branchSO3)  
       branchLiq = branchI * H%frac_I_CldG
       !
       ! HOCl + HI uptake coeff [1] & branch ratio [1] in trop ice cloud
       ! Assume same uptake coeff for HBr
       gammaIce = 0.22_dp * H%HCl_theta !same as HBr,no HOCl in ice cloud
       brIce    = 1.0_dp
       !
       ! Compute overall HOCl + HCl uptake rate accounting for cloud fraction
       k = k + CloudHet( H, srMw, gammaLiq, gammaIce, branchLiq, brIce )

    ENDIF
    !
    ! Assume HOCl is limiting, so recompute reaction rate accordingly
    k = kIIR1Ltd( C(ind_HOCl), C(ind_HI), k )

    ! Force to zero if HetRate flag is turned on
    IF ( H%TurnOffHetRates ) k = 0.0_dp

  END FUNCTION HOClUptkByHI



  FUNCTION HOClUptkBySALACL( H ) RESULT( k )
    !
    ! Computes the uptake rate [1/s] for the HOCl + SALACL reaction.
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
    !
    REAL(dp) :: brIce, gammaIce 
    REAL(dp) :: area, branchLiq, gammaLiq,    gammaAer      
    REAL(dp) :: branchBr, branchCl, branchI, branchHSO3, branchSO3
    REAL(dp) :: srMw

    !
    k    = 0.0_dp
    branchLiq    = 0.0_dp
    gammaAer = 0.0_dp
    gammaLiq = 0.0_dp
    srMw = SR_MW(ind_HOCl)
    !
    ! Compute HOCl + SALACL uptake in tropospheric liquid cloud
    IF ( .not. H%stratBox ) THEN
       !
       ! HOCl + SALACL uptake coeff [1] & branch ratio [1], liquid path
!       CALL Gam_HOCl_Cld( H, gamma, branchCl, dummy )
!       branch = branchCl * H%frac_Cl_CldA
      CALL Gam_HOCl_Cld(                                       &
             H, gammaLiq,                                       &
             H%H_conc_lCl, H%Cl_conc_Cld, H%Br_conc_Cld,        &
             H%I_conc_Cld, H%HSO3_aq, H%SO3_aq,                 &
             branchBr, branchCl, branchI, branchHSO3, branchSO3)  
       branchLiq = branchCl * H%frac_Cl_CldA

       !
       ! HOCl + HCl uptake rate [1/s] accounting for cloud fraction
       k = k + CloudHet( H, srMw, gammaLiq, 0.0_dp, branchLiq, 0.0_dp )
    ENDIF
    !
    ! Compute HOCl + SALACL uptake rate [1/s] on acidic aerosols in clear-sky
    IF ( H%SSA_is_Acid ) THEN
       CALL Gam_HOCl_Aer( H, gammaAer, H%aClRadi, H%H_conc_SSA, &
                   H%Cl_conc_SSA, H%Br_conc_SSA, H%I_conc_SSA, &
                   branchBr, branchCl, branchI )
       area = H%ClearFr * H%aClArea * H%f_Acid_SSA
       k    = k + Ars_L1K( area, H%aClRadi, gammaAer, srMw ) * branchCl
    ENDIF
    !
    ! Assume HOCl is limiting, so recompute reaction rate accordingly
    k = kIIR1Ltd( C(ind_HOCl), C(ind_SALACL), k )
  END FUNCTION HOClUptkBySALACL

  FUNCTION HOClUptkBySALCCL( H ) RESULT( k )
    !
    ! Computes the uptake rate [1/s] for the HOCl + SALCCL reaction.
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
    !
    REAL(dp) :: brIce, gammaIce
    REAL(dp) :: area, branchLiq, gammaLiq,    gammaAer      
    REAL(dp) :: branchBr, branchCl, branchI, branchHSO3, branchSO3
    REAL(dp) :: srMw
    !
    k    = 0.0_dp
    srMw = SR_MW(ind_HOCl)
    !
    ! Compute HOCl + SALACL uptake in tropospheric liquid cloud
    IF ( .not. H%stratBox ) THEN
       !
       ! HOCl + SALACL uptake coeff [1] & branch ratio [1], liquid path
       CALL Gam_HOCl_Cld(                                       &
             H, gammaLiq,                                       &
             H%H_conc_lCl, H%Cl_conc_Cld, H%Br_conc_Cld,        &
             H%I_conc_Cld, H%HSO3_aq, H%SO3_aq,                 &
             branchBr, branchCl, branchI, branchHSO3, branchSO3)  
       branchLiq =  branchCl * H%frac_Cl_CldC

       ! HOCl + HCl uptake rate [1/s] accounting for cloud fraction
       k = k + CloudHet( H, srMw, gammaLiq, 0.0_dp, branchLiq, 0.0_dp )
    ENDIF
    !
    ! Compute HOCl + SALCCL uptake rate [1/s] on acidic aerosols in clear-sky
    IF ( H%SSC_is_Acid ) THEN
       CALL Gam_HOCl_Aer( H, gammaAer, H%xRadi(SSC), H%H_conc_SSC, &
                   H%Cl_conc_SSC, H%Br_conc_SSC, H%I_conc_SSC, &
                   branchBr, branchCl, branchI )
       area = H%ClearFr * H%xArea(SSC) * H%f_Acid_SSC
       k    = k + Ars_L1K( area, H%xRadi(SSC), gammaAer, srMw ) * branchCl
    ENDIF
    !
    ! Assume HOCl is limiting, so recompute reaction rate accordingly
    k = kIIR1Ltd( C(ind_HOCl), C(ind_SALCCL), k )
  END FUNCTION HOClUptkBySALCCL

  FUNCTION HOClUptkByBrSALA( H ) RESULT( k )
    !
    ! Computes the uptake rate [1/s] for the HOCl + BrSALA = BrCl reaction.
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
    !
    REAL(dp) :: brIce, gammaIce !, dummy
    REAL(dp) :: area, branchLiq, gammaLiq,    gammaAer      
    REAL(dp) :: branchBr, branchCl, branchI, branchHSO3, branchSO3
    REAL(dp) :: srMw
    !
    k    = 0.0_dp
    branchLiq    = 0.0_dp
    gammaAer = 0.0_dp
    gammaLiq = 0.0_dp
    srMw = SR_MW(ind_HOCl)
    !
    ! Compute HOCl + SALACL uptake in tropospheric liquid cloud
    IF ( .not. H%stratBox ) THEN
       !
       ! HOCl + SALACL uptake coeff [1] & branch ratio [1], liquid path
       CALL Gam_HOCl_Cld(                                       &
             H, gammaLiq,                                       &
             H%H_conc_lCl, H%Cl_conc_Cld, H%Br_conc_Cld,        &
             H%I_conc_Cld, H%HSO3_aq, H%SO3_aq,                 &
             branchBr, branchCl, branchI, branchHSO3, branchSO3)  
       branchLiq = branchBr * H%frac_Br_CldA !HOClUptByBrSALA frac_Br_CldA........
       !
       ! HOCl + HCl uptake rate [1/s] accounting for cloud fraction
       k = k + CloudHet( H, srMw, gammaLiq, 0.0_dp, branchLiq, 0.0_dp )
    ENDIF
    !
    ! Compute HOCl + BrSALA uptake rate [1/s] on acidic aerosols in clear-sky
    IF ( H%SSA_is_Acid ) THEN
       CALL Gam_HOCl_Aer( H, gammaAer, H%aClRadi, H%H_conc_SSA, &
                   H%Cl_conc_SSA, H%Br_conc_SSA, H%I_conc_SSA, &
                   branchBr, branchCl, branchI )
       area = H%ClearFr * H%aClArea * H%f_Acid_SSA
       k    = k + Ars_L1k( area, H%aClRadi, gammaAer, srMw ) * branchBr
    ENDIF
    !
    ! Assume HOCl is limiting, so recompute reaction rate accordingly
    k = kIIR1Ltd( C(ind_HOCl), C(ind_BrSALA), k )
  END FUNCTION HOClUptkByBrSALA

  FUNCTION HOClUptkByBrSALC( H ) RESULT( k )
    !
    ! Computes the uptake rate [1/s] for the HOCl + SALCCL = Cl2 reaction.
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
    !
    REAL(dp) :: brIce, gammaIce
    REAL(dp) :: area, branchLiq, gammaLiq,    gammaAer      
    REAL(dp) :: branchBr, branchCl, branchI, branchHSO3, branchSO3
    REAL(dp) :: srMw
    !
    k    = 0.0_dp
    branchLiq    = 0.0_dp
    gammaAer = 0.0_dp
    gammaLiq = 0.0_dp
    srMw = SR_MW(ind_HOCl)
    !
    ! Compute HOCl + SALACL uptake in tropospheric liquid cloud
    IF ( .not. H%stratBox ) THEN
       !
       ! HOCl + SALACL uptake coeff [1] & branch ratio [1], liquid path
       CALL Gam_HOCl_Cld(                                       &
             H, gammaLiq,                                       &
             H%H_conc_lCl, H%Cl_conc_Cld, H%Br_conc_Cld,        &
             H%I_conc_Cld, H%HSO3_aq, H%SO3_aq,                 &
             branchBr, branchCl, branchI, branchHSO3, branchSO3)  
       branchLiq = branchBr* H%frac_Br_CldC 
       ! HOCl + HCl uptake rate [1/s] accounting for cloud fraction
       k = k + CloudHet( H, srMw, gammaLiq, 0.0_dp, branchLiq, 0.0_dp )
    ENDIF
    !
    ! Compute HOCl + SALCCL uptake rate [1/s] on acidic aerosols in clear-sky
    IF ( H%SSC_is_Acid ) THEN
       CALL Gam_HOCl_Aer( H, gammaAer, H%xRadi(SSC), H%H_conc_SSC, &
                   H%Cl_conc_SSC, H%Br_conc_SSC, H%I_conc_SSC, &
                   branchBr, branchCl, branchI )
       ! Branching ratio (depends on Br- / Cl- ratio)
       ! Assume same branching ratio for HOCl as HOBr for now

!       area = H%ClearFr * H%xArea(SSC)
       area = H%ClearFr * H%xArea(SSC) * H%f_Acid_SSC
       k    = k + Ars_L1k( area, H%xRadi(SSC), gammaAer, srMw ) * branchBr
    ENDIF
    !
    ! Assume HOCl is limiting, so recompute reaction rate accordingly
    k = kIIR1Ltd( C(ind_HOCl), C(ind_BrSALC), k )
  END FUNCTION HOClUptkByBrSALC




  FUNCTION HOClUptkByAERIA( H ) RESULT( k )
    !
    ! Computes the uptake rate [1/s] for the HOCl + AERIA = ICl reaction. [ARM, based on Bromine with some fixes ]
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
    !
    REAL(dp) :: brIce, gammaIce
    REAL(dp) :: area, branchLiq, gammaLiq,    gammaAer      
    REAL(dp) :: branchBr, branchCl, branchI, branchHSO3, branchSO3
    REAL(dp) :: srMw
    !
    k    = 0.0_dp
    branchLiq    = 0.0_dp
    gammaAer = 0.0_dp
    gammaLiq = 0.0_dp
    srMw = SR_MW(ind_HOCl)
    !
    ! Compute HOCl + SALACL uptake in tropospheric liquid cloud
    IF ( .not. H%stratBox ) THEN
       !
       ! HOCl + SALACL uptake coeff [1] & branch ratio [1], liquid path
       ! switch I for Br from previous BrSALA/BrSALC function [ARM]
       CALL Gam_HOCl_Cld(                                       &
             H, gammaLiq,                                       &
             H%H_conc_lCl, H%Cl_conc_Cld, H%Br_conc_Cld,        &
             H%I_conc_Cld, H%HSO3_aq, H%SO3_aq,                 &
             branchBr, branchCl, branchI, branchHSO3, branchSO3)      
       branchLiq = branchI * H%frac_I_CldA ![ARM] HOClUptByAERIA frac_I_CldA...........................
       !
       ! HOCl + HCl uptake rate [1/s] accounting for cloud fraction
       k = k + CloudHet( H, srMw, gammaLiq, 0.0_dp, branchLiq, 0.0_dp )
    ENDIF
    !
    ! Compute HOCl + BrSALA uptake rate [1/s] on acidic aerosols in clear-sky

    IF ( H%SSA_is_Acid ) THEN
!       CALL Gam_HOCl_Aer( H, H%aClRadi, H%H_conc_SSA, H%Cl_conc_SSA, gamma )
        CALL Gam_HOCl_Aer( H, gammaAer, H%aClRadi, H%H_conc_SSA, &
                   H%Cl_conc_SSA, H%Br_conc_SSA, H%I_conc_SSA, &
                   branchBr, branchCl, branchI )
       ! Uptake rate [1/s]
!       area = H%ClearFr * H%aClArea
       area = H%ClearFr * H%aClArea  * H%f_Acid_SSA 
       k    = k + Ars_L1k( area, H%aClRadi, gammaAer, srMw ) * branchI
    ENDIF
    !
    ! Assume HOCl is limiting, so recompute reaction rate accordingly
    k = kIIR1Ltd( C(ind_HOCl), C(ind_AERIA), k )
  END FUNCTION HOClUptkByAERIA

  FUNCTION HOClUptkByAERIC( H ) RESULT( k )
    !
    ! Computes the uptake rate [1/s] for the HOCl + AERIC = ICl reaction. [ARM]
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
    !
    REAL(dp) :: brIce, gammaIce !, dummy
    REAL(dp) :: area, branchLiq, gammaLiq,    gammaAer      
    REAL(dp) :: branchBr, branchCl, branchI, branchHSO3, branchSO3
    REAL(dp) :: srMw
    !
    k    = 0.0_dp
    branchLiq    = 0.0_dp
    gammaAer = 0.0_dp
    gammaLiq = 0.0_dp
    srMw = SR_MW(ind_HOCl)
    !
    ! Compute HOCl + SALACL uptake in tropospheric liquid cloud
    IF ( .not. H%stratBox ) THEN
       !
       ! HOCl + SALACL uptake coeff [1] & branch ratio [1], liquid path
       CALL Gam_HOCl_Cld(                                       &
             H, gammaLiq,                                       &
             H%H_conc_lCl, H%Cl_conc_Cld, H%Br_conc_Cld,        &
             H%I_conc_Cld, H%HSO3_aq, H%SO3_aq,                 &
             branchBr, branchCl, branchI, branchHSO3, branchSO3)         
       branchLiq = branchI * H%frac_I_CldC  ![ARM] HOClUptByAERIC frac_I_CldC......
       !
       ! HOCl + HCl uptake rate [1/s] accounting for cloud fraction
       k = k + CloudHet( H, srMw, gammaLiq, 0.0_dp, branchLiq, 0.0_dp )
    ENDIF
    !
    ! Compute HOCl + SALCCL uptake rate [1/s] on acidic aerosols in clear-sky
    IF ( H%SSC_is_Acid ) THEN
!       CALL Gam_HOCl_Aer( H, H%xRadi(SSC), H%H_conc_SSC, H%Cl_conc_SSC, gamma )
       CALL Gam_HOCl_Aer( H, gammaAer, H%xRadi(SSC), H%H_conc_SSC, &
                   H%Cl_conc_SSC, H%Br_conc_SSC, H%I_conc_SSC, &
                   branchBr, branchCl, branchI )
!       area = H%ClearFr * H%xArea(SSC)
       area = H%ClearFr * H%xArea(SSC) * H%f_Acid_SSC
       k    = k + Ars_L1k( area, H%xRadi(SSC), gammaLiq, srMw ) * branchI
    ENDIF
    !
    ! Assume HOCl is limiting, so recompute reaction rate accordingly
    ! If SALCCL is correct in other functions, change AERIC to SALCCL...............................
    k = kIIR1Ltd( C(ind_HOCl), C(ind_AERIC), k )
  END FUNCTION HOClUptkByAERIC




  FUNCTION HOClUptkByHSO3m( H ) RESULT( k )
    !
    ! Computes the uptake rate [1/s] for the HOCl + HSO3- reaction.
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
    !
    REAL(dp) :: branchLiq,   gammaLiq     
    REAL(dp) :: branchBr, branchCl, branchI, branchHSO3, branchSO3
    REAL(dp) :: srMw
    !
    k    = 0.0_dp
    branchLiq    = 0.0_dp
    gammaLiq = 0.0_dp
    srMw = SR_MW(ind_HOCl)
    !
    ! Compute HOCl + HSO3- uptake in tropospheric liquid cloud
    IF ( .not. H%stratBox ) THEN
       !
       ! HOCl + HSO3- uptake coeff [1] & branch ratio [1], liquid path
!       CALL Gam_HOCl_Cld( H, gamma, dummy, branchSO3 )
!       branch = branchSO3 * H%frac_HSO3_aq
       CALL Gam_HOCl_Cld(                                       &
             H, gammaLiq,                                       &
             H%H_conc_lCl, H%Cl_conc_Cld, H%Br_conc_Cld,        &
             H%I_conc_Cld, H%HSO3_aq, H%SO3_aq,                 &
             branchBr, branchCl, branchI, branchHSO3, branchSO3)        
       branchLiq = branchHSO3 * H%frac_HSO3_aq 

       !
       ! HOCl + HSO3- uptake rate [1/s] accounting for cloud fraction
       k = k + CloudHet( H, srMw, gammaLiq, 0.0_dp, branchLiq, 0.0_dp )
    ENDIF
    !
    ! Assume HOCl is limiting, so recompute reaction rate accordingly
    ! Convert SO2 to HSO3- with the HSO3-/SO2 ratio
!    k = kIIR1Ltd( C(ind_HOCl), C(ind_SO2), k ) * H%HSO3m
    k = kIIR1Ltd( C(ind_HOCl), C(ind_SO2), k )
  END FUNCTION HOClUptkByHSO3m

  FUNCTION HOClUptkBySO3mm( H ) RESULT( k )
    !
    ! Computes the uptake rate [1/s] for the HOCl + SO3-- reaction.
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
    !
    REAL(dp) :: branchLiq,   gammaLiq     
    REAL(dp) :: branchBr, branchCl, branchI, branchHSO3, branchSO3
    REAL(dp) :: srMw
    !
    k    = 0.0_dp
    branchLiq    = 0.0_dp
    gammaLiq = 0.0_dp
    srMw = SR_MW(ind_HOCl)
    !
    ! Compute HOCl + SO3-- uptake in tropospheric liquid cloud
    IF ( .not. H%stratBox ) THEN
       !
       ! HOCl + SO3-- uptake coeff [1] & branch ratio [1], liquid path
!       CALL Gam_HOCl_Cld( H, gamma, dummy, branchSO3 )
!       branch = branchSO3 * H%frac_SO3_aq
       CALL Gam_HOCl_Cld(                                       &
             H, gammaLiq,                                       &
             H%H_conc_lCl, H%Cl_conc_Cld, H%Br_conc_Cld,        &
             H%I_conc_Cld, H%HSO3_aq, H%SO3_aq,                 &
             branchBr, branchCl, branchI, branchHSO3, branchSO3)       
       branchLiq = branchSO3 * H%frac_SO3_aq
       !
       ! HOCl + SO3-- uptake rate [1/s] accounting for cloud fraction
       k = k + CloudHet( H, srMw, gammaLiq, 0.0_dp, branchLiq, 0.0_dp )
    ENDIF
    !
    ! Assume HOCl is limiting, so recompute reaction rate accordingly
    ! Convert SO2 to SO3-- with the SO3--/SO2 ratio
!    k = kIIR1Ltd( C(ind_HOCl), C(ind_SO2), k ) * H%SO3mm
    k = kIIR1Ltd( C(ind_HOCl), C(ind_SO2), k )
  END FUNCTION HOClUptkBySO3mm

  !=========================================================================
  ! Hetchem rate-law functions for iodine species
  ! (HI, HOI, I2O2, I2O3, I2O4, IONO2, IONO3)
  !=========================================================================

  SUBROUTINE Gam_IONO2_Aer( H, C_Br, C_Cl, C_I,gamma, branchBr, branchCl, branchI, branchH2O )
    !
    ! Calculates reactive uptake coefficients [1] for IONO2 + Br-
    ! and IONO2 + H2O.
    ! Rate constant information not available. Model after BrNO3.
    ! Adding Cl- did not increase the rate beyond BrNO3 + H2O,
    ! so this isn't calculated separately [Dieber et al., 2004]
    !
    TYPE(HetState), INTENT(IN) :: H
    REAL(dp), INTENT(IN)       :: C_Br     ! Br concentration (mol/L)
    REAL(dp), INTENT(IN)       :: C_Cl     ! Cl concentration (mol/L)
    REAL(dp), INTENT(IN)       :: C_I      ! I concentration (mol/L)
    REAL(dp), INTENT(OUT)      :: gamma    ! Rxn prob [1]
    REAL(dp), INTENT(OUT)      :: branchBr ! BrNO3 + HBr- branch ratio [1]
    REAL(dp), INTENT(OUT)      :: branchCl ! BrNO3 + HCl- branch ratio [1]
    REAL(dp), INTENT(OUT)      :: branchI  ! BrNO3 + HI- branch ratio [1]
    REAL(dp), INTENT(OUT)      :: branchH2O  ! BrNO3 + H2O branch ratio [1]

    !
    ! 1 / mass accum coeff
    REAL(dp), PARAMETER :: INV_AB = 1.0_dp / 0.063_dp   ! 1 / mass accum coeff
    ! H2k0 where H=henry's law constant and k0 = first-order rate
    ! constant for uptake of IONO2 in H2O
    ! The product of H and sqrt(k0) is experimentally determined (see IUPAC)
    REAL(dp), PARAMETER :: K_0    = 1.2e+5_dp ** 2.0_dp ! K_0 is the combined rate for H2O and Cl Deiber et al 2004
    ! Aqueous phase diffusion coefficient
    REAL(dp), PARAMETER :: D_l    = 5.0e-6_dp           ! Deiber et al 2004
    !
    REAL(dp) :: M_X, cavg, k_Br, k_I,k_tot, gb0, gb2, gb_tot !gbr
    !
    ! thermal velocity (cm/s)
    M_X      = MW(ind_IONO2) * 1.0e-3_dp
    cavg     = SQRT( EIGHT_RSTARG_T / ( H%PI * M_X ) ) * 100.0_dp
    !
    ! H2k2br cm2 s-1. H=henry's law constant, k2 = second order rate
    ! constant for ClNO3+Br
    ! This is similar to K_0 above. k0 = k2 * [Br-]
    k_Br     = 1.0e+12_dp * C_Br
    k_I     = 1.0e+12_dp * C_I ![A.Moon] was same as bromine
    !
    ! Calculate gb1 for IONO2 + Cl-
    ! Following [Deiber et al., 2004], gamma is not significantly different
    ! from IONO2 + H2O (gamma = 0.0244) independent of Cl- concentration,
    ! but BrCl rather than HOBr formed. gb2 can be calculated reversely from
    ! gb1 = gb0 hydrolysis
    gb0      = FOUR_R_T * 1.2e+5_dp * SQRT( D_l ) / cavg
    ! k_tot is the first order rate constant for the sum of IONO2+H2O and IONO2+Br-
    k_tot    = K_0 + k_Br  + k_I        !H2(k0+k2Br) [ARM]
    ! Prevent div by zero [ARM, added if statement]
    gamma    = 0.0_dp
    branchCl = 0.0_dp
    branchBr = 0.0_dp
    branchI  = 0.0_dp
    branchH2O  = 0.0_dp
    IF ( k_tot > 0.0_dp ) THEN
   	 gb_tot   = FOUR_R_T * SQRT( k_tot * D_l ) / cavg
   	 !
   	 ! Reaction probability for IONO2 + Br- [1]
   	 gamma    = 1.0_dp / ( INV_AB + 1.0_dp / gb_tot )
   	 !
   	 ! Branching ratio for IONO2 + HBr-
    	! NOTE: four way branch
    	branchBr = k_Br / k_tot
    	branchCl = 0.5_dp*K_0 / k_tot 
    	branchI  = k_I / k_tot
    	branchH2O  = branchCl
    ENDIF
  END SUBROUTINE Gam_IONO2_Aer


  SUBROUTINE Gam_IONO2_Ice( H, gamma, brHCl, brHBr, brH2O )
    !
    ! Computes the reactive uptake probability and branching ratio
    ! for IONO2 + H2O, IONO2 + HCl, and IONO2 + HBr in ice clouds
    !
    TYPE(HetState), INTENT(IN)  :: H             ! Hetchem State
    REAL(dp),       INTENT(OUT) :: gamma         ! Uptake prob [1]
    REAL(dp),       INTENT(OUT) :: brHCl         ! IONO2 + HCl branch ratio
    REAL(dp),       INTENT(OUT) :: brHBr         ! IONO2 + HBr branch ratio
    REAL(dp),       INTENT(OUT) :: brH2O         ! IONO2 + H2O branch ratio
    !
    !
    REAL(dp) :: g1, g2, g3
    !
    ! IONO2 + HCl uptake probability [1] (Crowley et al., 2010)
    g1    = 0.3_dp * H%HCl_theta                               ![ARM] 
    !
    ! IONO2 + HBr uptake probability [1] (Crowley et al., 2010)
    g2    = 6.6e-3_dp * EXP( 700.0_dp / TEMP ) * H%HBr_theta   ![ARM]
    !
    ! IONO2 + H2O uptake probability [1] (Crowley et al., 2010)
    g3    = 5.3e-4_dp * EXP( 1100.0_dp / TEMP )                ![ARM] 
    !
    ! Total reaction probability
    gamma = g1 + g2 + g3
    !
    ! Branching ratios for each path (HCl, HBr, H2O)
    brHCl = g1 / gamma
    brHBr = g2 / gamma
    brH2O = g3 / gamma
  END SUBROUTINE Gam_IONO2_Ice

  FUNCTION IuptkBySulf1stOrd( srMw, gamma, H ) RESULT( k )
    !
    ! Computes the reaction rate [1/s] for uptake of iodine species
    ! by sulfate (aerosol types #8 and #13).
    !
    REAL(dp),       INTENT(IN) :: srMw, gamma    ! sqrt( mol wt ), rxn prob
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
 
    REAL(dp)                   :: area           !new variable to add up sulf and sea salt area 

    area = H%xArea(SUL) + H%xArea(SSA)

    ! Uptake rate of iodine by tropospheric sulfate
    ! k = Ars_L1k( H%xArea(SUL), H%xRadi(SUL), gamma, srMw ) !commented this line out
    k = Ars_L1k(area, H%xRadi(SUL), gamma, srMw ) !new line with area added 
    !
    ! For UCX-based mechanisms also allow reaction on stratospheric
    ! sulfate liq aerosol if tropospheric sulfate is requested
    k = k + Ars_L1k( H%xArea(SLA), H%xRadi(SLA), gamma, srMw )
  END FUNCTION IuptkBySulf1stOrd

  FUNCTION IuptkBySALA1stOrd( srMw, gamma, H ) RESULT( k )
    !
    ! Computes the reaction rate [1/s] for uptake of iodine species
    ! by accumulation-mode (aka fine) sea-salt aerosol.
    !
    REAL(dp),       INTENT(IN) :: srMw, gamma    ! sqrt( mol wt ) rxn prob area
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
    !
    ! Exit if in the stratosphere
    k = 0.0_dp
    IF ( H%stratBox ) RETURN
    !
    k = Ars_L1k( H%xArea(SSA), H%xRadi(SSA), gamma, srMw )
  END FUNCTION IuptkbySALA1stOrd




  FUNCTION BruptkByAlkSALA1stOrd( srMw, gamma, H ) RESULT( k )
    !
    ! Computes the reaction rate [1/s] for uptake of iodine species
    ! by alkaline accumulation-mode (aka fine) sea-salt aerosol.
    !
    REAL(dp),       INTENT(IN) :: srMw, gamma    ! sqrt( mol wt ) rxn prob
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
    REAL(dp)                   :: ssarea         ! alkaline sea salt area
    !
    ! Exit if in the stratosphere
    k = 0.0_dp
    IF ( H%stratBox ) RETURN
    !
    IF ( H%SSA_is_Alk ) THEN
       ssarea = H%f_Alk_SSA * H%xArea(SSA)
       k = Ars_L1k( ssarea, H%xRadi(SSA), gamma, srMw )
    ENDIF
  END FUNCTION BruptkbyAlkSALA1stOrd


  FUNCTION CluptkByAlkSALA1stOrd( srMw, gamma, H ) RESULT( k )
    !
    ! Computes the reaction rate [1/s] for uptake of iodine species
    ! by alkaline accumulation-mode (aka fine) sea-salt aerosol.
    !
    REAL(dp),       INTENT(IN) :: srMw, gamma    ! sqrt( mol wt ) rxn prob
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
    REAL(dp)                   :: ssarea         ! alkaline sea salt area
    !
    ! Exit if in the stratosphere
    k = 0.0_dp
    IF ( H%stratBox ) RETURN
    !
    IF ( H%SSA_is_Alk ) THEN
       ssarea = H%f_Alk_SSA * H%xArea(SSA)
       k = Ars_L1k( ssarea, H%xRadi(SSA), gamma, srMw )
    ENDIF
  END FUNCTION CluptkbyAlkSALA1stOrd


  FUNCTION IuptkByAlkSALA1stOrd( srMw, gamma, H ) RESULT( k )
    !
    ! Computes the reaction rate [1/s] for uptake of iodine species
    ! by alkaline accumulation-mode (aka fine) sea-salt aerosol.
    !
    REAL(dp),       INTENT(IN) :: srMw, gamma    ! sqrt( mol wt ) rxn prob
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
    REAL(dp)                   :: ssarea         ! alkaline sea salt area
    !
    ! Exit if in the stratosphere
    k = 0.0_dp
    IF ( H%stratBox ) RETURN
    !
    IF ( H%SSA_is_Alk ) THEN
       ssarea = H%f_Alk_SSA * H%xArea(SSA)
       k = Ars_L1k( ssarea, H%xRadi(SSA), gamma, srMw )
    ENDIF
  END FUNCTION IuptkbyAlkSALA1stOrd

  FUNCTION BruptkBySALC1stOrd( srMw, gamma, H ) RESULT( k )
    !
    ! Computes the reaction rate [1/s] for uptake of bromine species
    ! by coarse-mode sea-salt aerosol. [ARM]
    !
    REAL(dp),       INTENT(IN) :: srMw, gamma    ! sqrt( mol wt ), rxn prob
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
    !
    ! Exit if in the stratosphere
    k = 0.0_dp
    IF ( H%stratBox ) RETURN
    !
    k = Ars_L1k( H%xArea(SSC), H%xRadi(SSC), gamma, srMw )
  END FUNCTION BruptkBySALC1stOrd

  FUNCTION CluptkBySALC1stOrd( srMw, gamma, H ) RESULT( k )
    !
    ! Computes the reaction rate [1/s] for uptake of chlorine species
    ! by coarse-mode sea-salt aerosol.
    !
    REAL(dp),       INTENT(IN) :: srMw, gamma    ! sqrt( mol wt ), rxn prob
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
    !
    ! Exit if in the stratosphere
    k = 0.0_dp
    IF ( H%stratBox ) RETURN
    !
    k = Ars_L1k( H%xArea(SSC), H%xRadi(SSC), gamma, srMw )
  END FUNCTION CluptkBySALC1stOrd

  FUNCTION IuptkBySALC1stOrd( srMw, gamma, H ) RESULT( k )
    !
    ! Computes the reaction rate [1/s] for uptake of iodine species
    ! by coarse-mode sea-salt aerosol.
    !
    REAL(dp),       INTENT(IN) :: srMw, gamma    ! sqrt( mol wt ), rxn prob
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
    !
    ! Exit if in the stratosphere
    k = 0.0_dp
    IF ( H%stratBox ) RETURN
    !
    k = Ars_L1k( H%xArea(SSC), H%xRadi(SSC), gamma, srMw )
  END FUNCTION IuptkBySALC1stOrd

  FUNCTION BruptkByAlkSALC1stOrd( srMw, gamma, H ) RESULT( k )
    !
    ! Computes the reaction rate [1/s] for uptake of iodine species
    ! by alkaline coarse-mode sea-salt aerosol.
    !
    REAL(dp),       INTENT(IN) :: srMw, gamma    ! sqrt( mol wt ), rxn prob
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
    REAL(dp)                   :: ssarea         ! alkaline sea salt area
    !
    ! Exit if in the stratosphere
    k = 0.0_dp
    IF ( H%stratBox ) RETURN
    !
    IF ( H%SSC_is_Alk ) THEN
       ssarea = H%f_Alk_SSC * H%xArea(SSC)
       k = Ars_L1K( ssarea, H%xRadi(SSC), gamma, srMw )
    ENDIF
  END FUNCTION BruptkByAlkSALC1stOrd

  FUNCTION CluptkByAlkSALC1stOrd( srMw, gamma, H ) RESULT( k )
    !
    ! Computes the reaction rate [1/s] for uptake of iodine species
    ! by alkaline coarse-mode sea-salt aerosol.
    !
    REAL(dp),       INTENT(IN) :: srMw, gamma    ! sqrt( mol wt ), rxn prob
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
    REAL(dp)                   :: ssarea         ! alkaline sea salt area
    !
    ! Exit if in the stratosphere
    k = 0.0_dp
    IF ( H%stratBox ) RETURN
    !
    IF ( H%SSC_is_Alk ) THEN
       ssarea = H%f_Alk_SSC * H%xArea(SSC)
       k = Ars_L1K( ssarea, H%xRadi(SSC), gamma, srMw )
    ENDIF
  END FUNCTION CluptkByAlkSALC1stOrd



  FUNCTION IuptkByAlkSALC1stOrd( srMw, gamma, H ) RESULT( k )
    !
    ! Computes the reaction rate [1/s] for uptake of iodine species
    ! by alkaline coarse-mode sea-salt aerosol.
    !
    REAL(dp),       INTENT(IN) :: srMw, gamma    ! sqrt( mol wt ), rxn prob
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
    REAL(dp)                   :: ssarea         ! alkaline sea salt area
    !
    ! Exit if in the stratosphere
    k = 0.0_dp
    IF ( H%stratBox ) RETURN
    !
    IF ( H%SSC_is_Alk ) THEN
       ssarea = H%f_Alk_SSC * H%xArea(SSC)
       k = Ars_L1K( ssarea, H%xRadi(SSC), gamma, srMw )
    ENDIF
  END FUNCTION IuptkByAlkSALC1stOrd


  FUNCTION IbrkdnByAcidBrSALA( srMw, conc, gamma, H ) RESULT( k )
    !
    ! Breakdown of iodine species on acidic sea-salt (accumulation mode)
    ! Assume a ratio of IBr:ICl = 0.15:0.85
    !
    REAL(dp),       INTENT(IN) :: srMw, conc, gamma
    TYPE(HetState), INTENT(IN) :: H
    REAL(dp)                   :: k, ssarea
    !
    ! Exit if in the stratosphere
    k = 0.0_dp
    IF ( H%stratBox ) RETURN
    !
    IF ( H%SSA_is_Acid ) THEN
       ssarea = H%f_Acid_SSA * H%xArea(SSA)
       k = 0.15_dp * Ars_L1K( ssarea, H%xRadi(SSA), srMw, gamma )
       k = kIIR1Ltd( conc, C(ind_BrSALA), k ) ! conc is limiting, so update k
    ENDIF
  END FUNCTION IbrkdnbyAcidBrSALA

  FUNCTION IbrkdnByAcidBrSALC( srMw, conc, gamma, H ) RESULT( k )
    !
    ! Breakdown of iodine species on acidic sea-salt (accumulation mode)
    ! Assume a ratio of IBr:ICl = 0.15:0.85
    !
    REAL(dp),       INTENT(IN) :: srMw, conc, gamma
    TYPE(HetState), INTENT(IN) :: H
    REAL(dp)                   :: k, ssarea
    !
    ! Exit if in the stratosphere
    k = 0.0_dp
    IF ( H%stratBox ) RETURN
    !
    IF ( H%SSC_is_Acid ) THEN
       ssarea = H%f_Acid_SSC * H%xArea(SSC)
       k = 0.15_dp * Ars_L1K( ssarea, H%xRadi(SSC), srMw, gamma )
       k = kIIR1Ltd( conc, C(ind_BrSALC), k ) ! conc is limiting, so update k
    ENDIF
  END FUNCTION IbrkdnbyAcidBrSALC

  FUNCTION IONO2uptkByH2O( H ) RESULT( k )
    !
    ! Computes the reaction rate [1/s] for IONO2 + H2O = HOI + HNO3
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! Rxn rate [1/s]
    !
    REAL(dp) :: area, conc, gamma, srMw
    REAL(dp) :: branchLiq, branchH2O
    REAL(dp) :: gammaIce, branchIce, dum1, dum2
    REAL(dp) :: dummy1, dummy2, dummy3
    !
    k    = 0.0_dp
    srMw = SR_MW(ind_IONO2)

    ! Rxn rate of IONO2 + H2O on fine sea salt in clear sky
    CALL Gam_IONO2_Aer(                                          &
         H, H%Br_conc_SSA, H%Cl_conc_SSA, H%I_conc_SSA,            &
         gamma, dummy1, dummy2, dummy3,  branchH2O              )
    area      = H%ClearFr * H%aClArea
    branchLiq = branchH2O 
    k         = k + Ars_L1K( area, H%aClRadi, gamma, srMw ) * branchLiq

    !
    ! Tropopsheric sulfate (use T-dependent gamma, cf Deiber et al 2004)
!    area  = H%ClearFr * H%xArea(SUL)
!    gamma = MAX( ( 0.0021_dp * TEMP - 0.561_dp ), 0.0_dp )
!    k     = k + Ars_L1K( area, H%xRadi(SUL), gamma, srMw )
    !
    ! Stratospheric liquid aerosol
    k = k + H%xArea(SLA) * H%KHETI_SLA(IONO2_plus_H2O)
    !
    ! Irregular ice cloud
    area  = H%ClearFr * H%xArea(IIC)
    gamma = 0.3_dp
    IF ( H%natSurface ) gamma = 0.001_dp
    k = k + Ars_L1K( area, H%xRadi(IIC), gamma, srMw )

    IF ( .not. H%stratBox ) THEN

    ! IONO2 + H2O in tropospheric cloud
!    k = k + CloudHet( H, srMw, gamLiq, gamIce, 1.0_dp, 1.0_dp )
       CALL Gam_IONO2_Aer(                                          &
            H, H%Br_conc_Cld, H%Cl_conc_Cld, H%I_conc_Cld,            &
            gamma, dummy1, dummy2, dummy3,  branchH2O              )

       branchLiq = branchH2O
    !

       ! Assume no IONO2 + H2O in tropospheric ice cloud.
       ! Note that ClNO3 + H2O occurs on trop. ice cloud
       gammaIce  =  0.0_dp
       branchIce = 0.0_dp

      ! IONO2 + H2O uptake prob [1] in tropospheric ice cloud.
      ! use same rate parameters as for BrNO3 + H2O on trop. ice cloud
       CALL Gam_IONO2_Ice( H, gammaIce, dum1, dum2, branchIce ) !should this be IONO2_ice?

    ! Also account for cloudy grid box
    ! Use gamma(liquid) = gamma(ice) = 0.01, to make the uptake coefficient
    ! consistent with hydrolysis in aerosols (T. Sherwen, 28 Sep 2021)
!    k = k + CloudHet( H, srMw, 0.01_dp, 0.01_dp, 1.0_dp, 1.0_dp )
      k = k + CloudHet( H, srMw, gamma, gammaIce, branchLiq, branchIce )

    ENDIF

    !
    ! Also account for cloudy grid box
    ! Use gamma(liquid) = gamma(ice) = 0.01, to make the uptake coefficient
    ! consistent with hydrolysis in aerosols (T. Sherwen, 28 Sep 2021)
!    k = k + CloudHet( H, srMw, 0.01_dp, 0.01_dp, 1.0_dp, 1.0_dp )
    !
    ! Assume IONO2 is limiting, so update the reaction rate accordingly
    k = kIIR1Ltd( C(ind_IONO2), C(ind_H2O), k )
  END FUNCTION IONO2uptkByH2O

  FUNCTION IONO2uptkByHBr( H ) RESULT( k )
    !
    ! Computes the reaction rate [1/s] of IONO2(g) + HBr-.
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! Rxn rate [1/s]
    !
    REAL(dp) :: branchBr, branchLiq, branchIce, dum1
    REAL(dp) :: dum2,     gamma,     gammaIce,  srMw
    REAL(dp) :: dummy1, dummy2, dummy3

    !
    k    = 0.0_dp
    srMw = SR_MW(ind_IONO2)
    !
    IF ( .not. H%stratBox ) THEN
       !
       ! IONO2  + HBr uptake rate in tropospheric liquid cloud
       CALL Gam_IONO2_Aer(                                          &
            H, H%Br_conc_Cld, H%Cl_conc_Cld, H%I_conc_Cld,            &
            gamma, dummy1, dummy2, dummy3, branchBr             )
       branchLiq = branchBr * H%frac_Br_CldG
       !
       ! no IONO2  + HBr uptake rate in tropospheric ice cloud
       ! Note that this does happen for ClNO3 so may add later
 !      gammaIce  = 0.0_dp
 !      branchIce = 0.0_dp
       ! IONO2 + HBr uptake rate in tropospheric ice cloud
       ! Use same rate parameters as for BrNO3 + HBr in ice cloud
       CALL Gam_IONO2_Ice( H, gammaIce, dum1, branchIce, dum2 ) !should this be IONO2_ice
       !
       ! ClNO3 + HBr overall uptake rate, accounting for cloud fraction
!       k = CloudHet( H, srMw, 0.0_dp, gammaIce, 0.0_dp, branchIce )
       k = CloudHet( H, srMw, gamma, gammaIce, branchLiq, branchIce )
    ENDIF
    !
    ! Assume ClNO3 is limiting, so recompute reaction rate accordingly
    k = kIIR1Ltd( C(ind_IONO2), C(ind_HBr), k )
  END FUNCTION IONO2uptkByHBr

  FUNCTION IONO2uptkByHCl( H ) RESULT( k )
    !
    ! Computes uptake rate for IONO2(g) + HCl(l,s)
    ! in tropospheric ice clouds only
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn prob[1], rxn rate [1/s]
    REAL(dp)                   :: srMw           ! local vars
    REAL(dp)                   :: gammaIce, branchIce, dum1, dum2
    REAL(dp)                   :: gamma, branchLiq, branchCl
    REAL(dp) :: dummy1, dummy2, dummy3

    !
    k    = 0.0_dp
    srMw = SR_MW(ind_IONO2)
    !
    ! Apply IONO2  uptake in stratosphere
    ! NOTE: NAT and ICE both use the same gamma = 0.3
    IF ( .not. H %stratBox ) RETURN

       ! IONO2 + HCl uptake rate in tropospheric liquid cloud
       CALL Gam_IONO2_Aer(                                          &
            H, H%Br_conc_Cld, H%Cl_conc_Cld, H%I_conc_Cld,            &
            gamma, dummy1, dummy2, dummy3, branchCl             )
       branchLiq = branchCl * H%frac_Cl_CldG

       ! IONO2 + HCl uptake rate in tropospheric ice cloud
       ! Use same rate parameters as for BrNO3 + HCl in trop. ice cloud
       CALL Gam_IONO2_Ice( H, gammaIce, branchIce, dum1, dum2 ) !should this be IONO2_ice

!       k = k + CloudHet( H, srMw, 0.0_dp, gammaIce, 0.0_dp, branchIce )
       k = k + CloudHet( H, srMw, gamma, gammaIce, branchLiq, branchIce )

    ! Assume IONO2 is limiting, so update the removal rate accordingly
    k = kIIR1Ltd( C(ind_IONO2), C(ind_HCl), k )

  END FUNCTION IONO2uptkByHCl






  FUNCTION IONO2uptkByHI( H ) RESULT( k )
    !
    ! Computes uptake rate for IONO2(g) + HCl(l,s)
    ! in tropospheric ice clouds only
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn prob[1], rxn rate [1/s]
    REAL(dp)                   :: srMw           ! local vars
    REAL(dp)                   :: gammaIce, branchIce, dum1, dum2
    REAL(dp)                   :: gamma, branchLiq, branchI
    REAL(dp) :: dummy1, dummy2, dummy3

    !
    k    = 0.0_dp
    srMw = SR_MW(ind_IONO2)
    !
    ! Apply IONO2 uptake in stratosphere
    ! NOTE: NAT and ICE both use the same gamma = 0.3
    IF ( .not. H %stratBox ) RETURN

       ! IONO2 + HCl uptake rate in tropospheric liquid cloud
       CALL Gam_IONO2_Aer(                                          &
            H, H%Br_conc_Cld, H%Cl_conc_Cld, H%I_conc_Cld,            &
            gamma, dummy1, dummy2, dummy3, branchI            )
       branchLiq = branchI * H%frac_I_CldG

       ! IONO2 + HI uptake rate in tropospheric ice cloud
       ! Use same rate parameters as for BrNO3 + HCl in trop. ice cloud
       CALL Gam_IONO2_Ice( H, gammaIce, branchIce, dum1, dum2 ) !should this be IONO2_ice

!       k = k + CloudHet( H, srMw, 0.0_dp, gammaIce, 0.0_dp, branchIce )
       k = k + CloudHet( H, srMw, gamma, gammaIce, branchLiq, branchIce )

    ! Assume IONO2 is limiting, so update the removal rate accordingly
    k = kIIR1Ltd( C(ind_IONO2), C(ind_HI), k )

  END FUNCTION IONO2uptkByHI


  FUNCTION IONO2uptkByBrSALA( H ) RESULT( k )
    !
    ! Computes rxn rate [1/s] of IONO2 + BrSALA.
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! Rxn rate [1/s]
    !
    REAL(dp) :: area, branch, branchBr, gamma, srMw
    REAL(dp) :: dummy1, dummy2, dummy3
    !
    k    = 0.0_dp
    srMw = SR_MW(ind_IONO2)
    !
    ! First compute uptake of IONO2+ BrSALA in tropospheric cloud
    IF ( .not. H%stratBox ) THEN
       !
       ! Compute IONO2 + BrSALA uptake rate & branching ratio
       CALL Gam_IONO2_Aer(                                      &
            H, H%Br_conc_Cld, H%Cl_conc_Cld, H%I_conc_Cld,      &
            gamma, dummy1, dummy2, dummy3, branchBr             )
       branch = branchBr * H%frac_Br_CldA
       !
       ! Compute IONO2 + BrSALA uptake rate accounting for cloud fraction
       k = k + CloudHet( H, srMw, gamma, 0.0_dp, branch, 0.0_dp )
    ENDIF
    !
    ! Compute uptake rate of IONO2 + BrSALA in clear sky
    CALL Gam_IONO2_Aer(                                      &
         H, H%Br_conc_SSA, H%Cl_conc_SSA, H%I_conc_SSA,      &
         gamma, dummy1, dummy2, dummy3,  branchBr            )
    area = H%ClearFr * H%aClArea
    k    = k + Ars_L1K( area, H%aClRadi, gamma, srMw ) * branchBr
    !
    ! Assume IONO2 is limiting, so recompute reaction rate accordingly
    k = kIIR1Ltd( C(ind_IONO2), C(ind_BrSALA), k )
  END FUNCTION IONO2uptkByBrSALA

  FUNCTION IONO2uptkByBrSALC( H ) RESULT( k )
    !
    ! Computes rxn rate [1/s] of IONO2 + BrSALC.
    !
    TYPE(HetState), INTENT(IN) :: H
    REAL(dp)                   :: k
    !
    REAL(dp) :: area, branch, branchBr, gamma, srMw
    REAL(dp) :: dummy1, dummy2, dummy3
    !
    k    = 0.0_dp
    srMw = SR_MW(ind_IONO2)
    !
    ! First compute uptake of IONO2 + BrSALA in tropospheric cloud
    IF ( .not. H%stratBox ) THEN
       !
       ! Compute IONO2 + BrSALA uptake rate & branching ratio
       CALL Gam_IONO2_Aer(                                      &
            H, H%Br_conc_Cld, H%Cl_conc_Cld, H%I_conc_Cld,      &
            gamma, dummy1, dummy2, dummy3, branchBr             )
       branch = branchBr * H%frac_Br_CldC
       !
       ! Compute IONO2 + BrSALC uptake rate accounting for cloud fraction
       k = k + CloudHet( H, srMw, gamma, 0.0_dp, branch, 0.0_dp )
    ENDIF
    !
    ! Compute uptake rate of IONO2 + BrSALA in clear sky
    CALL Gam_IONO2_Aer(                                      &
         H, H%Br_conc_SSA, H%Cl_conc_SSA, H%I_conc_SSA,      &
         gamma, dummy1, dummy2, dummy3,  branchBr            )
    area = H%ClearFr * H%xArea(SSC)
    k    = k + Ars_L1K( area, H%xRadi(SSC), gamma, srMw ) * branchBr
    !
    ! Assume ClNO3 is limiting, so recompute reaction rate accordingly
    k = kIIR1Ltd( C(ind_IONO2), C(ind_BrSALC), k )
  END FUNCTION IONO2uptkByBrSALC


  FUNCTION IONO2uptkBySALACL( H ) RESULT( k )
    !
    ! Computes rxn rate [1/s] of IONO2 + SALACL.
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! Rxn rate [1/s]
    !
    REAL(dp) :: area, branch, branchCl, gamma, srMw
    REAL(dp) :: dummy1, dummy2, dummy3
    !
    k    = 0.0_dp
    srMw = SR_MW(ind_IONO2)
    !
    ! First compute uptake of IONO2+ SALACL in tropospheric cloud
    IF ( .not. H%stratBox ) THEN
       !
       ! Compute IONO2 + SALACL uptake rate & branching ratio
       CALL Gam_IONO2_Aer(                                      &
            H, H%Br_conc_Cld, H%Cl_conc_Cld, H%I_conc_Cld,      &
            gamma, dummy1, dummy2, dummy3, branchCl             )
       branch = branchCl * H%frac_Cl_CldA
       !
       ! Compute IONO2 + BrSALA uptake rate accounting for cloud fraction
       k = k + CloudHet( H, srMw, gamma, 0.0_dp, branch, 0.0_dp )
    ENDIF
    !
    ! Compute uptake rate of IONO2 + SALACL in clear sky
    CALL Gam_IONO2_Aer(                                      &
         H, H%Br_conc_SSA, H%Cl_conc_SSA, H%I_conc_SSA,      &
         gamma, dummy1, dummy2, dummy3,  branchCl            )
    area = H%ClearFr * H%aClArea
    k    = k + Ars_L1K( area, H%aClRadi, gamma, srMw ) * branchCl
    !
    ! Assume IONO2 is limiting, so recompute reaction rate accordingly
    k = kIIR1Ltd( C(ind_IONO2), C(ind_SALACL), k )
  END FUNCTION IONO2uptkBySALACL

  FUNCTION IONO2uptkBySALCCL( H ) RESULT( k )
    !
    ! Computes rxn rate [1/s] of IONO2 + SALCCL.
    !
    TYPE(HetState), INTENT(IN) :: H
    REAL(dp)                   :: k
    !
    REAL(dp) :: area, branch, branchCl, gamma, srMw
    REAL(dp) :: dummy1, dummy2, dummy3
    !
    k    = 0.0_dp
    srMw = SR_MW(ind_IONO2)
    !
    ! First compute uptake of IONO2 + SALCCL in tropospheric cloud
    IF ( .not. H%stratBox ) THEN
       !
       ! Compute IONO2 + SALCCL uptake rate & branching ratio
       CALL Gam_IONO2_Aer(                                      &
            H, H%Br_conc_Cld, H%Cl_conc_Cld, H%I_conc_Cld,      &
            gamma, dummy1, dummy2, dummy3, branchCl             )
       branch = branchCl * H%frac_Cl_CldC
       !
       ! Compute IONO2 + SALCCL uptake rate accounting for cloud fraction
       k = k + CloudHet( H, srMw, gamma, 0.0_dp, branch, 0.0_dp )
    ENDIF
    !
    ! Compute uptake rate of IONO2 + SALCCL in clear sky
    CALL Gam_IONO2_Aer(                                      &
         H, H%Br_conc_SSA, H%Cl_conc_SSA, H%I_conc_SSA,      &
         gamma, dummy1, dummy2, dummy3,  branchCl            )
    area = H%ClearFr * H%xArea(SSC)
    k    = k + Ars_L1K( area, H%xRadi(SSC), gamma, srMw ) * branchCl
    !
    ! Assume ClNO3 is limiting, so recompute reaction rate accordingly
    k = kIIR1Ltd( C(ind_IONO2), C(ind_SALCCL), k )
  END FUNCTION IONO2uptkBySALCCL






  FUNCTION IONO2uptkByAERIA( H ) RESULT( k )
    !
    ! Computes rxn rate [1/s] of IONO2 + AERIA.
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! Rxn rate [1/s]
    !
    REAL(dp) :: area, branch, branchI, gamma, srMw
    REAL(dp) :: dummy1, dummy2, dummy3
    !
    k    = 0.0_dp
    srMw = SR_MW(ind_IONO2)
    !
    ! First compute uptake of IONO2+ AERIA in tropospheric cloud
    IF ( .not. H%stratBox ) THEN
       !
       ! Compute IONO2 + AERIA uptake rate & branching ratio
       CALL Gam_IONO2_Aer(                                      &
            H, H%Br_conc_Cld, H%Cl_conc_Cld, H%I_conc_Cld,      &
            gamma, dummy1, dummy2, dummy3, branchI             )
       branch = branchI * H%frac_I_CldA
       !
       ! Compute IONO2 + AERIA uptake rate accounting for cloud fraction
       k = k + CloudHet( H, srMw, gamma, 0.0_dp, branch, 0.0_dp )
    ENDIF
    !
    ! Compute uptake rate of IONO2 + AERIA in clear sky
    CALL Gam_IONO2_Aer(                                      &
         H, H%Br_conc_SSA, H%Cl_conc_SSA, H%I_conc_SSA,      &
         gamma, dummy1, dummy2, dummy3,  branchI            )
    area = H%ClearFr * H%aClArea
    k    = k + Ars_L1K( area, H%aClRadi, gamma, srMw ) * branchI
    !
    ! Assume IONO2 is limiting, so recompute reaction rate accordingly
    k = kIIR1Ltd( C(ind_IONO2), C(ind_AERIA), k )
  END FUNCTION IONO2uptkByAERIA

  FUNCTION IONO2uptkByAERIC( H ) RESULT( k )
    !
    ! Computes rxn rate [1/s] of IONO2 + AERIC.
    !
    TYPE(HetState), INTENT(IN) :: H
    REAL(dp)                   :: k
    !
    REAL(dp) :: area, branch, branchI, gamma, srMw
    REAL(dp) :: dummy1, dummy2, dummy3
    !
    k    = 0.0_dp
    srMw = SR_MW(ind_IONO2)
    !
    ! First compute uptake of IONO2 + AERIC in tropospheric cloud
    IF ( .not. H%stratBox ) THEN
       !
       ! Compute IONO2 + AERIC uptake rate & branching ratio
       CALL Gam_IONO2_Aer(                                      &
            H, H%Br_conc_Cld, H%Cl_conc_Cld, H%I_conc_Cld,      &
            gamma, dummy1, dummy2, dummy3, branchI             )
       branch = branchI * H%frac_I_CldC
       !
       ! Compute IONO2 + AERIC uptake rate accounting for cloud fraction
       k = k + CloudHet( H, srMw, gamma, 0.0_dp, branch, 0.0_dp )
    ENDIF
    !
    ! Compute uptake rate of IONO2 + AERIC in clear sky
    CALL Gam_IONO2_Aer(                                      &
         H, H%Br_conc_SSA, H%Cl_conc_SSA, H%I_conc_SSA,      &
         gamma, dummy1, dummy2, dummy3,  branchI            )
    area = H%ClearFr * H%xArea(SSC)
    k    = k + Ars_L1K( area, H%xRadi(SSC), gamma, srMw ) * branchI
    !
    ! Assume IONO2 is limiting, so recompute reaction rate accordingly
    k = kIIR1Ltd( C(ind_IONO2), C(ind_AERIC), k )
  END FUNCTION IONO2uptkByAERIC







  FUNCTION IbrkdnByAcidSALACl( srMw, conc, gamma, H ) RESULT( k )
    !
    ! Breakdown of iodine species on acidic sea-salt (accumulation mode)
    ! Assume a ratio of IBr:ICl = 0.15:0.85
    !
    REAL(dp),       INTENT(IN) :: srMw, conc, gamma
    TYPE(HetState), INTENT(IN) :: H
    REAL(dp)                   :: k, ssarea
    !
    ! Exit if in the stratosphere
    k = 0.0_dp
    IF ( H%stratBox ) RETURN
    !
    IF ( H%SSA_is_Acid ) THEN
       ssarea = H%f_Acid_SSA * H%xArea(SSA)
       k = 0.85_dp * Ars_L1K( ssarea, H%xRadi(SSA), srMw, gamma )
       k = kIIR1Ltd( conc, C(ind_SALACl), k ) ! conc is limiting, so update k
    ENDIF
  END FUNCTION IbrkdnbyAcidSALACl

  FUNCTION IbrkdnByAcidSALCCl( srMw, conc, gamma, H ) RESULT( k )
    !
    ! Breakdown of iodine species on acidic sea-salt (accumulation mode)
    ! Assume a ratio of IBr:ICl = 0.15:0.85
    !
    REAL(dp),       INTENT(IN) :: srMw, conc, gamma
    TYPE(HetState), INTENT(IN) :: H
    REAL(dp)                   :: k, ssarea
    !
    ! Exit if in the stratosphere
    k = 0.0_dp
    IF ( H%stratBox ) RETURN
    !
    IF ( H%SSC_is_Acid ) THEN
       ssarea = H%f_Acid_SSC * H%xArea(SSC)
       k = 0.85_dp * ARs_L1K( ssarea, H%xRAdi(SSC), srMw, gamma )
       k = kIIR1Ltd( conc, C(ind_SALCCl), k ) ! conc is limiting, so update k
    ENDIF
  END FUNCTION IbrkdnbyAcidSALCCl

  SUBROUTINE Gam_HOI_Aer( H,  gamma, radius, C_Hp, C_Clm, C_Brm, C_Im, C_DOM,  &
                           branchBr, branchCl, branchI, branchDOM, branchDOMc           )

    !
    ! Returns uptake probability [1] for HOI on aerosols.
    !
    TYPE(HetState), INTENT(IN)  :: H             ! Hetchem State
    REAL(dp),       INTENT(IN)  :: radius        ! Aerosol radius
    REAL(dp),       INTENT(IN)  :: C_Hp          ! H+ concentration
    REAL(dp),       INTENT(IN)  :: C_Clm         ! Cl- concentration
    REAL(dp),       INTENT(IN)  :: C_Brm         ! Br- concentration
    REAL(dp),       INTENT(IN)  :: C_Im          ! I- concentration [A.Moon]
    REAL(dp),       INTENT(IN)  :: C_DOM         ! DOM concentration [A.Moon]
    REAL(dp),       INTENT(OUT) :: gamma         ! Uptake probability [A.Moon]
    REAL(dp),       INTENT(OUT) :: branchBr      ! HOI + Br- branch ratio [1]
    REAL(dp),       INTENT(OUT) :: branchCl      ! HOI  + Cl- branch ratio [A.Moon]
    REAL(dp),       INTENT(OUT) :: branchI       ! HOI  + I- branch ratio [A.Moon]
    REAL(dp),       INTENT(OUT) :: branchDOM     ! HOI  + DOM branch ratio [A.Moon]
    REAL(dp),       INTENT(OUT)  :: branchDOMc     ! HOI  + DOM branch ratio [A.Moon]
    !
    REAL(dp) :: M_X,   cavg,      H_X
    REAL(dp) :: l_r,   C_Hp1,     C_Hp2, C_Hp3, C_Hp4 ![A.Moon 2024/08/01]
    REAL(dp) :: k_tot, k_HOI_Cl, k_HOI_Br, k_HOI_I, k_HOI_DOM, k_HOI_DOMc,gb_tot ![A.Moon]

    !
    REAL(dp), PARAMETER :: INV_AB = 1.0_dp / 0.6_dp ! Inv. mass accum coef
    REAL(dp), PARAMETER :: D_l    = 1.4e-5_dp       ! Amman et al, ACP, 2013
    !
    ! Henry's law
    H_X       = ( HENRY_K0(ind_HOI) * CON_ATM_BAR )                         &
              * EXP( HENRY_CR(ind_HOI) * ( 1.0_dp/TEMP - INV_T298 ) )
    !
    ! Thermal velocity [cm/s]
    M_X       = MW(ind_HOI) * 1.0e-3_dp
    cavg      = SQRT( EIGHT_RSTARG_T / ( H%PI * M_X ) ) * 100.0_dp
    !
    ! Follow Roberts et al, (2014)
    C_Hp1     = MAX( MIN( C_Hp, 1.0e-6_dp ), 1.0e-9_dp ) !H+ dependence Cl
    C_Hp2     = MAX( MIN( C_Hp, 1.0e-2_dp ), 1.0e-6_dp ) !H+ dependence Br and I
    C_Hp3     = MAX( MIN( C_Hp, 1.0e-2_dp ), 1.0e-6_dp ) ! H+-dependence SOI pH range (fine)
    C_Hp4     = MAX( MIN( C_Hp, 1.0e-2_dp ), 1.0e-6_dp ) ! H+-dependence SOI pH range (coarse)
    !
    ! Rates for each HOI + {Cl-, Br-, I-, DOM} rxn
    k_HOI_Cl = 2.3e+10_dp * C_Clm     * C_Hp1  ! Liu & Margerum, EST, 2001
    k_HOI_Br = 1.6e+10_dp * C_Brm     * C_Hp2  ! Lower Est. same as HOBr Roberts et al. 2014
    k_HOI_I  = 1.6e+10_dp * C_Im      * C_Hp2  ! [A.Moon] was same as Br
    !Rate for DOM pathway to exceed the recycling pathways combined in aerosol = 6.0e+11_dp
    !k_HOI_DOM = 1.0e+4_dp * C_DOM * C_Hp3   !Pechtyl et al. (2005) k est. 10^5 to 10^7 M-1 s-1 
    !k_HOI_DOMc = 1.0e+5_dp * C_DOM * C_Hp4  !Needs to be high to get coarse mode
    IF ( C_Hp3 >= 10.0_dp**(-7.0_dp) ) THEN
        k_HOI_DOM = 1.0e+5_dp * (H%DOM_conc_Cld)* C_Hp3
        k_HOI_DOMc = 1.0e+5_dp * (H%DOM_conc_Cld) * C_Hp3 ! estimated (so it competes with recycling) + acidity
    ELSE
        k_HOI_DOM = 0.0_dp   ! No reaction for pH>6
        k_HOI_DOMc = 0.0_dp   ! No reaction for pH>6
    ENDIF
    k_HOI_DOM = 0.0_dp   ! turn this off temporarily
    k_HOI_DOMc = 0.0_dp   ! No reaction for pH>6

    k_tot     = k_HOI_Cl  + k_HOI_Br + k_HOI_I + k_HOI_DOM +k_HOI_DOMc !  [A.Moon] 2024/08/01
    !
    ! Compute reactive uptake coefficient [unitless], prevent div by zero
    ! l_r is diffusive length scale [cm];
    ! gb is Bulk reaction coefficient [unitless]
    gamma     = 0.0_dp
    branchCl = 0.0_dp
    branchBr = 0.0_dp
    branchI  = 0.0_dp
    branchDOM  = 0.0_dp
    branchDOMc  = 0.0_dp
    IF ( k_tot > 0.0_dp ) THEN
       l_r    = SQRT( D_l / k_tot )
       gb_tot = FOUR_R_T * H_X * l_r * k_tot / cavg
       gb_tot = gb_tot * ReactoDiff_Corr( radius, l_r )
       gamma  = 1.0_dp / ( INV_AB + 1.0 / gb_tot )
       branchBr  = k_HOI_Br / k_tot
       branchCl  = k_HOI_Cl / k_tot
       branchI   = k_HOI_I  / k_tot
       branchDOM = k_HOI_DOM  / k_tot
       branchDOMc = k_HOI_DOMc  / k_tot
    ENDIF
  END SUBROUTINE Gam_HOI_Aer

  SUBROUTINE Gam_HOI_Cld( H,         gamma,                                    &
                           C_Hp, C_Clm, C_Brm, C_Im,  C_HSO3m, C_SO3m, C_DOM,  &
                           branchBr, branchCl, branchI,                        &
                           branchHSO3, branchSO3, branchDOM, branchDOMc        )
    !
    !
    ! Returns uptake probability for HOI in clouds.
    !
    TYPE(HetState), INTENT(IN)  :: H        ! Hetchem species metadata
    REAL(dp),       INTENT(IN)  :: C_Hp          ! H+ concentration
    REAL(dp),       INTENT(IN)  :: C_Clm         ! Cl- concentration
    REAL(dp),       INTENT(IN)  :: C_Brm         ! Br- concentration
    REAL(dp),       INTENT(IN)  :: C_Im          ! I- concentration [ARM]
    REAL(dp),       INTENT(IN)  :: C_HSO3m       ! HSO3 concentration 
    REAL(dp),       INTENT(IN)  :: C_SO3m        ! SO3  concentration 
    REAL(dp),       INTENT(IN)  :: C_DOM         ! DOM  concentration

    REAL(dp),       INTENT(OUT) :: gamma         ! Uptake probability [1/s]
    REAL(dp),       INTENT(OUT) :: branchBr      ! HOI + Br- branch ratio [1]
    REAL(dp),       INTENT(OUT) :: branchCl      ! HOI + Cl- branch ratio [A.Moon]
    REAL(dp),       INTENT(OUT) :: branchI       ! HOI + I- branch ratio [A.Moon]
    REAL(dp),       INTENT(OUT) :: branchHSO3    ! HOI + HSO3 branch ratio [A.Moon]
    REAL(dp),       INTENT(OUT) :: branchSO3     ! HOI + SO3  branch ratio [A.Moon]
    REAL(dp),       INTENT(OUT) :: branchDOM     ! HOI + DOM  branch ratio (fine) [A.Moon]
    REAL(dp),       INTENT(OUT) :: branchDOMc    ! HOI + DOM  branch ratio (coarse) [A.Moon]

    !
    REAL(dp) :: gd,   M_X,  cavg,  H_X,   gb_tot
    REAL(dp) :: ybr2, l_r,  C_Hp1, C_Hp2, C_Hp3, C_Hp4  ! [ARM 2024/08/01]
    REAL(dp) :: k_HOI_Br, k_HOI_Cl, k_HOI_I, k_HOI_HSO3,k_HOI_SO3, k_HOI_DOM, k_HOI_DOMc, k_tot
 
    !
    REAL(dp), PARAMETER :: INV_AB = 1.0_dp / 0.6_dp ! Inv. mass accum coef
    REAL(dp), PARAMETER :: D_l    = 1.4e-5_dp       ! Amman et al, ACP, 2013
    !
    ! Henry's law
    H_X    = ( HENRY_K0(ind_HOI) * CON_ATM_BAR )                            &
           * EXP( HENRY_CR(ind_HOI) * ( 1.0_dp/TEMP - INV_T298 ) )
    !
    ! Thermal velocity [cm/s]
    M_X    = MW(ind_HOI) * 1.0e-3_dp
    cavg   = SQRT( EIGHT_RSTARG_T / ( H%PI * M_X ) ) * 100.0_dp
    !
    ! Follow Roberts et al, (2014)
    C_Hp1  = MIN( H%H_conc_lCl, 1.0e-6_dp ) !pH 6-9 for Cl
    C_Hp2  = MIN( H%H_conc_lCl, 1.0e-2_dp ) !pH-2-6 for Br and I
    C_Hp3  = MIN( H%H_conc_lCl, 1.0e-2_dp ) !limited pH rang for fine mode
    C_Hp4  = MIN( H%H_conc_lCl, 1.0e-2_dp ) !pH-2-9 for DOM,to span all rxn pH for HOI+X-

    C_Hp1  = MAX( C_Hp1,        1.0e-9_dp )
    C_Hp2  = MAX( C_Hp2,        1.0e-6_dp )
    C_Hp3  = MAX( C_Hp3,        1.0e-6_dp )!pH-2-6,since too efficient at high pH+no Cl recycle
    C_Hp4  = MAX( C_Hp4,        1.0e-6_dp )!same as fine mode
    !
    ! Rates for each HOI + {Cl-, Br-, I-, HSO3-, HSO3--} rxn. Use same rate coefficient as for HOBr
    k_HOI_Cl     = 2.3e+10_dp * H%Cl_conc_Cld * C_Hp1  ! Liu & Margerum, EST, 2001
    k_HOI_Br     = 1.6e+10_dp * H%Br_conc_Cld * C_Hp2  ! ??
    k_HOI_I      = 1.6e+10_dp * H%I_conc_Cld * C_Hp2   ! ?? [A.Moon] was 1.6e10
    k_HOI_HSO3   = 2.6e+7_dp  * H%HSO3_aq ! Liu and Abbatt, GRL, 2020
    k_HOI_SO3    = 5.0e+9_dp  * H%SO3_aq  ! Troy & Margerum, Inorg. Chem., 1991
   ! Ensure that the HOI + DOM reaction only occurs for cloud pH between 2 and 5
    IF ( C_Hp3 >= 10.0_dp**(-7.0_dp) ) THEN
        k_HOI_DOM = 1.0e+5_dp * (H%DOM_conc_Cld)* C_Hp3
        k_HOI_DOMc = 1.0e+5_dp * (H%DOM_conc_Cld) * C_Hp3 ! estimated (so it competes with recycling) + acidity
    ELSE
        k_HOI_DOM = 0.0_dp   ! No reaction for pH>6
        k_HOI_DOMc = 0.0_dp   ! No reaction for pH>6
    ENDIF
    !k_HOI_DOMc = 1.0e+4_dp * (H%DOM_conc_Cld) * C_Hp4
    !k_HOI_DOM    = 1.0e+4_dp  * (H%DOM_conc_Cld) * C_Hp3     !old rate calculation
    ! Total rate
    k_tot  = k_HOI_Cl + k_HOI_Br + k_HOI_I + k_HOI_HSO3 + k_HOI_SO3 + k_HOI_DOM+ k_HOI_DOMc
    !
    ! Compue reactive uptake coefficient [unitless], prevent div by zero
    ! l_r is diffusive length scale [cm];
    ! gb is Bulk reaction coefficient [unitless]
    gamma  = 0.0_dp
    branchCl = 0.0_dp
    branchBr = 0.0_dp
    branchI  = 0.0_dp
    branchHSO3 = 0.0_dp
    branchSO3 = 0.0_dp
    branchDOM = 0.0_dp
    branchDOMc = 0.0_dp
    IF ( k_tot > 0.0_dp ) THEN
       l_r    = SQRT( D_l / k_tot )
       gb_tot = FOUR_R_T * H_X * l_r * k_tot / cavg
       gb_tot = gb_tot * ReactoDiff_Corr( H%rLiq, l_r )
       gamma  = 1.0_dp / ( INV_AB + 1.0 / gb_tot )
       branchBr = k_HOI_Br / k_tot
       branchCl = k_HOI_Cl / k_tot
       branchI  = k_HOI_I / k_tot
       branchHSO3 = k_HOI_HSO3 / k_tot
       branchSO3 = k_HOI_SO3 / k_tot
       branchDOM = k_HOI_DOM / k_tot
       branchDOMc = k_HOI_DOMc / k_tot
    ENDIF
  END SUBROUTINE Gam_HOI_Cld

  SUBROUTINE Gam_HOI_Ice( H, gamma, branch_HCl, branch_HBr )
    !
    ! Calculates total reactive uptake coefficient for
    ! HOI + HCl and HOI + HBr in ice clouds.
    !
    TYPE(HetState), INTENT(IN)  :: H              ! Hetchem State
    REAL(dp),       INTENT(OUT) :: gamma          ! Total rxn prob [1]
    REAL(dp),       INTENT(OUT) :: branch_HCl     ! HCl branch ratio
    REAL(dp),       INTENT(OUT) :: branch_HBr     ! HBr branch ratio
    !
    REAL(dp) :: gamma_HCl, gamma_HBr              ! local vars
    !
    ! Overall uptake prob. of  HOI+HCl and HOI+HBr together
    gamma_HCl = H%HCl_theta * 0.25_dp
    gamma_HBr = H%HBr_theta * 4.8e-4_dp * EXP( 1240.0_dp / TEMP )
    gamma     = gamma_HCl + gamma_HBr
    !
    ! Branching ratios HCl/total and HBr/total
    branch_HCl = 0.0_dp
    branch_HBr = 0.0_dp
    IF ( gamma > 0.0_dp ) THEN
       branch_HCl = gamma_HCl / gamma
       branch_HBr = gamma_HBr / gamma
    ENDIF
  END SUBROUTINE Gam_HOI_Ice

  FUNCTION HOIUptkByHBr( H ) RESULT( k )
    !
    ! Computes the uptake rate [1/s] for the HOBr + HBr reaction
    ! in the stratosphere and in tropospheric clouds.
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
    !
    REAL(dp) :: brIce, gammaIce, dummy
    REAL(dp) :: branchLiq, gammaLiq         
    REAL(dp) :: branchBr, branchCl, branchI, branchHSO3, branchSO3, branchDOM, branchDOMc
    REAL(dp) :: srMw
    !
    k        = 0.0_dp
    brIce    = 0.0_dp
    branchLiq    = 0.0_dp
    gammaIce = 0.0_dp
    gammaLiq = 0.0_dp
    srMw     = SR_MW(ind_HOI)
    !
!    IF ( H%stratBox ) THEN
!       !
!       ! Uptake on tropospheric (origin) sulfate in stratosphere
!       gammaLiq = 0.25_dp
!       k = k + Ars_L1k( H%xArea(SUL), H%xRadi(SUL), gammaLiq, srMw )
!       !
!       ! Uptake on strat sulfate liquid aerosol
!       k = k + H%xArea(SLA) * H%KHETI_SLA(HOBr_plus_HBr) !should this be HOI
!       !
!       ! Uptake on irregular ice cloud
!       gammaIce = 0.3_dp
!       IF ( H%natSurface ) gammaIce = 0.001_dp
!       k = k + Ars_L1k( H%xArea(IIC), H%xRadi(IIC), gammaIce, srMw )
!       !
!    ELSE

    IF ( .not. H%stratBox ) THEN
       !
       ! HOI + HBr rxn probability in tropospheric liquid cloud  [ARM] 2024/08/01
       CALL Gam_HOI_Cld(                                                 &
             H, gammaLiq,                                                &
             H%H_conc_lCl, H%Cl_conc_Cld, H%Br_conc_Cld,                 &
             H%I_conc_Cld, H%DOM_conc_Cld, H%HSO3_aq, H%SO3_aq,          &
             branchBr, branchCl, branchI, branchHSO3, branchSO3, branchDOM, branchDOMc)
      
       branchLiq = branchBr * H%frac_Br_CldG       !
       ! Overall probability of HOI uptake and
       ! ice-path branching ratio for HOI + HBr
 !      CALL Gam_HOI_Ice( H, gammaIce, dummy, brIce )
       !
       ! Compute overall HOI removal rate in cloud
       k = k + CloudHet( H, srMw, gammaLiq, gammaIce, branchLiq, brIce )
       !
    ENDIF

    ! Assume HOI is limiting, so update the removal rate accordingly
    k = kIIR1Ltd( C(ind_HOI), C(ind_HBr), k )
  END FUNCTION HOIUptkByHBr

  FUNCTION HOIUptkByHCl( H ) RESULT( k )
    !
    ! Computes the uptake rate [1/s] for the HOI + HCl reaction
    ! which only occurs in the stratosphere.
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
    !
    REAL(dp) :: brIce, gammaIce, dummy
    REAL(dp) :: area, branchLiq, gammaLiq,    gammaAer      
    REAL(dp) :: branchBr, branchCl, branchI, branchHSO3, branchSO3, branchDOM, branchDOMc
    REAL(dp) :: srMw
    !
    k        = 0.0_dp
    brIce    = 0.0_dp
    branchLiq    = 0.0_dp
    gammaIce = 0.0_dp
    gammaLiq = 0.0_dp
    srMw     = SR_MW(ind_HOI)
    !
!    IF ( H%stratBox ) THEN
!       !
!       ! Uptake on tropospheric (origin) sulfate in stratosphere
!       gammaLiq = 0.2_dp
!       k = k + Ars_L1k( H%xArea(SUL), H%xRadi(SUL), gammaLiq, srMw )
!       !
!       ! Uptake on strat sulfate liquid aerosol
!       k = k + H%xArea(SLA) * H%KHETI_SLA(HOBr_plus_HCl) !should this be HOI
!       !
!       ! Uptake on irregular ice cloud
!       gammaIce = 0.3_dp
!       IF ( H%natSurface ) gammaIce = 0.1_dp
!       k = k + Ars_L1k( H%xArea(IIC), H%xRadi(IIC), gammaIce, srMw )
!       !
!    ELSE

    IF ( .not. H%stratBox ) THEN
       !
       ! HOI + HCl rxn probability in tropospheric liquid cloud  [ARM] 2024/08/01
       CALL Gam_HOI_Cld(                                                 &
             H, gammaLiq,                                                &
             H%H_conc_lCl, H%Cl_conc_Cld, H%Br_conc_Cld,                 &
             H%I_conc_Cld, H%DOM_conc_Cld, H%HSO3_aq, H%SO3_aq,          &
             branchBr, branchCl, branchI, branchHSO3, branchSO3, branchDOM, branchDOMc)
  
       branchLiq = branchCl * H%frac_Cl_CldG       
       ! Overall probability of HOBr uptake and
       ! ice-path branching ratio for HOBr + HCl
!       CALL Gam_HOI_Ice( H, gammaIce, brIce, dummy )
       !
       ! Compute overall HOBr removal rate in cloud
       k = k + CloudHet( H, srMw, gammaLiq, gammaIce, branchLiq, brIce )
       !
    ENDIF

    ! Assume HOI is limiting, so update the removal rate accordingly
    k = kIIR1Ltd( C(ind_HOI), C(ind_HCl), k )
  END FUNCTION HOIUptkByHCl


  FUNCTION HOIUptkByHI( H ) RESULT( k )
    !
    ! Computes the uptake rate [1/s] for the HOI + HI reaction
    ! in the stratosphere and in tropospheric clouds.
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
    !
    REAL(dp) :: brIce, gammaIce, dummy
    REAL(dp) :: branchLiq, gammaLiq         
    REAL(dp) :: branchBr, branchCl, branchI, branchHSO3, branchSO3, branchDOM, branchDOMc
    REAL(dp) :: srMw
    !
    k        = 0.0_dp
    brIce    = 0.0_dp
    branchLiq    = 0.0_dp
    gammaIce = 0.0_dp
    gammaLiq = 0.0_dp
    srMw     = SR_MW(ind_HOI)
    !
!    IF ( H%stratBox ) THEN
!       !
!       ! Uptake on tropospheric (origin) sulfate in stratosphere
!       gammaLiq = 0.25_dp
!       k = k + Ars_L1k( H%xArea(SUL), H%xRadi(SUL), gammaLiq, srMw )
!       !
!       ! Uptake on strat sulfate liquid aerosol
!       k = k + H%xArea(SLA) * H%KHETI_SLA(HOBr_plus_HBr) !should this be HOI
!       !
!       ! Uptake on irregular ice cloud
!       gammaIce = 0.3_dp
!       IF ( H%natSurface ) gammaIce = 0.001_dp
!       k = k + Ars_L1k( H%xArea(IIC), H%xRadi(IIC), gammaIce, srMw )
!       !
!    ELSE

    IF ( .not. H%stratBox ) THEN
       !
       ! HOI + HI rxn probability in tropospheric liquid cloud  [ARM] 2024/08/01
       CALL Gam_HOI_Cld(                                                 &
             H, gammaLiq,                                                &
             H%H_conc_lCl, H%Cl_conc_Cld, H%Br_conc_Cld,                 &
             H%I_conc_Cld, H%DOM_conc_Cld, H%HSO3_aq, H%SO3_aq,          &
             branchBr, branchCl, branchI, branchHSO3, branchSO3, branchDOM, branchDOMc)
       
       branchLiq = branchI * H%frac_I_CldG       !
       ! Overall probability of HOI uptake and
       ! ice-path branching ratio for HOI + HBr
 !      CALL Gam_HOI_Ice( H, gammaIce, dummy, brIce )
       !
       ! Compute overall HOI removal rate in cloud
       k = k + CloudHet( H, srMw, gammaLiq, gammaIce, branchLiq, brIce )
       !
    ENDIF

    ! Assume HOI is limiting, so update the removal rate accordingly
    k = kIIR1Ltd( C(ind_HOI), C(ind_HI), k )
  END FUNCTION HOIUptkByHI


  FUNCTION HOIUptkByBrSALA( H ) RESULT( k )
    !
    ! Computes the uptake rate [1/s] for the HOI + BrSALA reaction.
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
    !
    REAL(dp) :: brIce, gammaIce, dummy
    REAL(dp) :: area, branchLiq, gammaLiq,    gammaAer      
    REAL(dp) :: branchBr, branchCl, branchI, branchDOM, branchDOMc,branchHSO3, branchSO3
    REAL(dp) :: srMw

    !
    k        = 0.0_dp
    branchLiq    = 0.0_dp
    gammaAer = 0.0_dp
    gammaLiq = 0.0_dp
    srMw     = SR_MW(ind_HOI)
    !

    IF ( H%stratBox ) RETURN

!    IF (  .not. H%stratBox ) THEN
       !
       ! HOI + Br- rxn probability in tropospheric liquid cloud. Assume same rate constants
       ! for HOI + Br-/Cl- as HOBr + Br-/Cl- because Mossinger & Cox [2001] show that the
       ! gamma values for the HOI reactions is the same as for the HOBr reactions
       CALL Gam_HOI_Cld(                                                 &
             H, gammaLiq,                                                &
             H%H_conc_lCl, H%Cl_conc_Cld, H%Br_conc_Cld,                 &
             H%I_conc_Cld, H%DOM_conc_Cld, H%HSO3_aq, H%SO3_aq,          &
             branchBr, branchCl, branchI, branchHSO3, branchSO3, branchDOM, branchDOMc)
        ! Branching ratio for liquid path of HOBr + BrSALA in cloud
       branchLiq = branchBr * H%frac_Br_CldA       !
       ! Compute overall HOI removal rate in cloud
       k = k + CloudHet( H, srMw, gammaLiq, 0.0_dp, branchLiq, 0.0_dp )
       !
!    ENDIF
    !
    ! Now consider HOI uptake by acidic BrSALA in clear-sky
    IF ( H%SSA_is_Acid ) THEN

       ! Uptake probability [1]
       CALL Gam_HOI_Aer( H, gammaAer, H%aClRadi, H%H_conc_SSA,                 &
                   H%Cl_conc_SSA, H%Br_conc_SSA, H%I_conc_SSA, H%DOM_conc_SSA, &
                   branchBr, branchCl, branchI, branchDOM, branchDOMc          )
       area = H%ClearFr * H%aClArea * H%f_Acid_SSA
!       ssarea = H%ClearFr * (1.0_dp - H%f_Alk_SSA) * H%xArea(SSA)
!       k = 0.15_dp * IuptkBySALA1stOrd( srMw, gamma, H )
       k = k + Ars_L1K( area, H%xRadi(SSA), srMw, gammaAer ) * branchBr
    ENDIF

       k = kIIR1Ltd( C(ind_HOI), C(ind_BrSALA), k ) ! HOI is limiting, so update k

  END FUNCTION HOIUptkByBrSALA

  FUNCTION HOIUptkByBrSALC( H ) RESULT( k )
    !
    ! Computes the uptake rate [1/s] for the HOI + BrSALA reaction.
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
    !
    REAL(dp) :: brIce, gammaIce, dummy
    REAL(dp) :: area, branchLiq, gammaLiq,    gammaAer      
    REAL(dp) :: branchBr, branchCl, branchI, branchDOM, branchDOMc,branchHSO3, branchSO3
    REAL(dp) :: srMw
    !
    k        = 0.0_dp
    branchLiq    = 0.0_dp
    gammaAer = 0.0_dp
    gammaLiq = 0.0_dp
    srMw     = SR_MW(ind_HOI)
    !

    IF ( H%stratBox ) RETURN

!    IF (  .not. H%stratBox ) THEN
       !
       ! HOI + Br- rxn probability in tropospheric liquid cloud.  Assume same rate constants
       ! for HOI + Br-/Cl- as HOBr + Br-/Cl- because Mossinger & Cox [2001] show that the
       ! gamma values for the HOI reactions is the same as for the HOBr reactions
       CALL Gam_HOI_Cld(                                                 &
             H, gammaLiq,                                                &
             H%H_conc_lCl, H%Cl_conc_Cld, H%Br_conc_Cld,                 &
             H%I_conc_Cld, H%DOM_conc_Cld, H%HSO3_aq, H%SO3_aq,          &
             branchBr, branchCl, branchI, branchHSO3, branchSO3, branchDOM, branchDOMc)
       ! Branching ratio for liquid path of HOBr + BrSALC in cloud 
       branchLiq = branchBr * H%frac_Br_CldC       !
       ! Compute overall HOI removal rate in cloud
       k = k + CloudHet( H, srMw, gammaLiq, 0.0_dp, branchLiq , 0.0_dp )
       !
!    ENDIF
    !
    ! Now consider HOI uptake by acidic BrSALA in clear-sky
    IF ( H%SSC_is_Acid ) THEN

      ! Uptake probability [1]
       CALL Gam_HOI_Aer( H, gammaAer, H%xRadi(SSC), H%H_conc_SSC,              &
                   H%Cl_conc_SSC, H%Br_conc_SSC, H%I_conc_SSC, H%DOM_conc_SSC, &
                   branchBr, branchCl, branchI, branchDOM, branchDOMc           )
       area = H%ClearFr * H%xArea(SSC) * H%f_Acid_SSC
       !ssarea = H%ClearFr * (1.0_dp - H%f_Alk_SSC) * H%xArea(SSC)
       k = k + Ars_L1K( area, H%xRadi(SSC), srMw, gammaAer ) * branchBr
    ENDIF

       k = kIIR1Ltd( C(ind_HOI), C(ind_BrSALC), k ) ! HOI is limiting, so update k

  END FUNCTION HOIUptkByBrSALC








  FUNCTION HOIUptkBySALACl( H ) RESULT( k )
    !
    ! Computes the uptake rate [1/s] for the HOI + SALACl reaction.
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
    !
    REAL(dp) :: brIce, gammaIce, dummy
    REAL(dp) :: area, branchLiq, gammaLiq,    gammaAer      
    REAL(dp) :: branchBr, branchCl, branchI, branchDOM, branchDOMc, branchHSO3, branchSO3
    REAL(dp) :: srMw
    !
    k        = 0.0_dp
    branchLiq    = 0.0_dp
    gammaAer = 0.0_dp
    gammaLiq = 0.0_dp
    srMw     = SR_MW(ind_HOI)
    !

    IF ( H%stratBox ) RETURN

!    IF (  .not. H%stratBox ) THEN
       !
       ! HOI + Cl- rxn probability in tropospheric liquid cloud. Assume same rate constants
       ! for HOI + Br-/Cl- as HOBr + Br-/Cl- because Mossinger & Cox [2001] show that the
       ! gamma values for the HOI reactions is the same as for the HOBr reactions
       CALL Gam_HOI_Cld(                                                 &
             H, gammaLiq,                                                &
             H%H_conc_lCl, H%Cl_conc_Cld, H%Br_conc_Cld,                 &
             H%I_conc_Cld, H%DOM_conc_Cld, H%HSO3_aq, H%SO3_aq,          &
             branchBr, branchCl, branchI, branchHSO3, branchSO3, branchDOM, branchDOMc)
       branchLiq = branchCl * H%frac_Cl_CldA
       !
       ! Compute overall HOI removal rate in cloud
       k = k + CloudHet( H, srMw, gammaLiq, 0.0_dp, branchLiq, 0.0_dp )
       !
!    ENDIF
    !
    ! Now consider HOI uptake by acidic SALACl in clear-sky
    IF ( H%SSA_is_Acid ) THEN

       ! Uptake probability [1]
       CALL Gam_HOI_Aer( H, gammaAer, H%aClRadi, H%H_conc_SSA,                 &
                   H%Cl_conc_SSA, H%Br_conc_SSA, H%I_conc_SSA, H%DOM_conc_SSA, &
                   branchBr, branchCl, branchI, branchDOM, branchDOMc )

        area = H%ClearFr * H%aClArea * H%f_Acid_SSA
!       ssarea = H%ClearFr * (1.0_dp - H%f_Alk_SSA) * H%xArea(SSA)
!       k = 0.15_dp * IuptkBySALA1stOrd( srMw, gamma, H )
       k    = k + Ars_L1K( area, H%aClRadi, gammaAer, srMw ) * branchCl
    ENDIF

       k = kIIR1Ltd( C(ind_HOI), C(ind_SALACl), k ) ! HOI is limiting, so update k

  END FUNCTION HOIUptkBySALACl

  FUNCTION HOIUptkBySALCCl( H ) RESULT( k )
    !
    ! Computes the uptake rate [1/s] for the HOI + BrSALA reaction.
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
    !
    REAL(dp) :: brIce, gammaIce, dummy
    REAL(dp) :: area, branchLiq, gammaLiq,    gammaAer      
    REAL(dp) :: branchBr, branchCl, branchI, branchDOM, branchDOMc, branchHSO3, branchSO3
    REAL(dp) :: srMw
    !
    k        = 0.0_dp
    branchLiq    = 0.0_dp
    gammaAer = 0.0_dp
    gammaLiq = 0.0_dp
    srMw     = SR_MW(ind_HOI)
    !

    IF ( H%stratBox ) RETURN

!    IF (  .not. H%stratBox ) THEN
       !
       ! HOI + Cl- rxn probability in tropospheric liquid cloud.  Assume same rate constants
       ! for HOI + Br-/Cl- as HOBr + Br-/Cl- because Mossinger & Cox [2001] show that the
       ! gamma values for the HOI reactions is the same as for the HOBr reactions
       CALL Gam_HOI_Cld(                                                 &
             H, gammaLiq,                                                &
             H%H_conc_lCl, H%Cl_conc_Cld, H%Br_conc_Cld,                 &
             H%I_conc_Cld, H%DOM_conc_Cld, H%HSO3_aq, H%SO3_aq,          &
             branchBr, branchCl, branchI, branchHSO3, branchSO3, branchDOM, branchDOMc)
       branchLiq = branchCl * H%frac_Cl_CldC       
       ! Compute overall HOBr removal rate in cloud
       k = k + CloudHet( H, srMw, gammaLiq, 0.0_dp, branchLiq, 0.0_dp )
       !
!    ENDIF
    !
    ! Now consider HOI uptake by acidic BrSALA in clear-sky
    IF ( H%SSC_is_Acid ) THEN

      ! Uptake probability [1]
       CALL Gam_HOI_Aer( H, gammaAer, H%xRadi(SSC), H%H_conc_SSC,              &
                   H%Cl_conc_SSC, H%Br_conc_SSC, H%I_conc_SSC, H%DOM_conc_SSC, &
                   branchBr, branchCl, branchI, branchDOM, branchDOMc          )
       area = H%ClearFr * H%xArea(SSC) * H%f_Acid_SSC
       !ssarea = H%ClearFr * (1.0_dp - H%f_Alk_SSC) * H%xArea(SSC)
       k    = k + Ars_L1K( area, H%xRadi(SSC), gammaAer, srMw ) * branchCl
    ENDIF

       k = kIIR1Ltd( C(ind_HOI), C(ind_SALCCl), k ) ! HOI is limiting, so update k

  END FUNCTION HOIUptkBySALCCl

  FUNCTION HOIUptkByAERIA( H ) RESULT( k )
    !
    ! Computes the uptake rate [1/s] for the HOI + AERIA = I2 reaction. [ARM]
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
    !
    REAL(dp) :: brIce, gammaIce, dummy
    REAL(dp) :: area, branchLiq, gammaLiq,    gammaAer      
    REAL(dp) :: branchBr, branchCl, branchI, branchDOM, branchDOMc, branchHSO3, branchSO3
    REAL(dp) :: srMw
    !
    k        = 0.0_dp
    branchLiq    = 0.0_dp
    gammaAer = 0.0_dp
    gammaLiq = 0.0_dp
    srMw     = SR_MW(ind_HOI)
    !

    IF ( H%stratBox ) RETURN

!    IF (  .not. H%stratBox ) THEN
       !
       ! HOI + I- rxn probability in tropospheric liquid cloud. Assume same rate constants
       ! for HOI + Br-/Cl-/I- as HOBr + Br-/Cl-/I- because Mossinger & Cox [2001] show that the
       ! gamma values for the HOI reactions is the same as for the HOBr reactions 
       ! [ARM 8/1/2024] added k_HOI_I, and H%I_over_Cl_Cld (kept same as Br), iLiq, H%frac_I_CldA
       CALL Gam_HOI_Cld(                                                 &
             H, gammaLiq,                                                &
             H%H_conc_lCl, H%Cl_conc_Cld, H%Br_conc_Cld,                 &
             H%I_conc_Cld, H%DOM_conc_Cld, H%HSO3_aq, H%SO3_aq,          &
             branchBr, branchCl, branchI, branchHSO3, branchSO3, branchDOM, branchDOMc)
 
       branchLiq = branchI * H%frac_I_CldA 
       ! Compute overall HOI removal rate in cloud
       k = k + CloudHet( H, srMw, gammaLiq, 0.0_dp, branchLiq, 0.0_dp )
       !
!    ENDIF
    !
    ! Now consider HOI uptake by acidic AERIA in clear-sky
    IF ( H%SSA_is_Acid ) THEN

       ! Uptake probability [1]
       CALL Gam_HOI_Aer( H, gammaAer, H%aClRadi, H%H_conc_SSA,                 &
                   H%Cl_conc_SSA, H%Br_conc_SSA, H%I_conc_SSA, H%DOM_conc_SSA, &
                   branchBr, branchCl, branchI, branchDOM, branchDOMc          )
       ! Uptake rate [1/s]
        area = H%ClearFr * H%aClArea * H%f_Acid_SSA 
!       ssarea = H%ClearFr * (1.0_dp - H%f_Alk_SSA) * H%xArea(SSA)
!       k = 0.15_dp * IuptkBySALA1stOrd( srMw, gamma, H )
       k = k + Ars_L1K( area, H%xRadi(SSA), srMw, gammaAer ) * branchI
    ENDIF

       k = kIIR1Ltd( C(ind_HOI), C(ind_AERIA), k ) ! HOI is limiting, so update k

  END FUNCTION HOIUptkByAERIA

  FUNCTION HOIUptkByAERIC( H ) RESULT( k )
    !
    ! Computes the uptake rate [1/s] for the HOI + AERIA reaction.
    ! [ARM 8/1/2024] added k_HOI_I, iLiq,H%I_over_Cl_Cld
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
    !
    REAL(dp) :: brIce, gammaIce, dummy
    REAL(dp) :: area, branchLiq, gammaLiq,    gammaAer      
    REAL(dp) :: branchBr, branchCl, branchI, branchDOM, branchDOMc, branchHSO3, branchSO3
    REAL(dp) :: srMw
    !
    k        = 0.0_dp
    branchLiq    = 0.0_dp
    gammaAer = 0.0_dp
    gammaLiq = 0.0_dp
    srMw     = SR_MW(ind_HOI)
    !

    IF ( H%stratBox ) RETURN

!    IF (  .not. H%stratBox ) THEN
       !
       ! HOI + I- rxn probability in tropospheric liquid cloud.  Assume same rate constants
       ! for HOI + Br-/Cl-/I- as HOBr + Br-/Cl-/I- because Mossinger & Cox [2001] show that the
       ! gamma values for the HOI reactions is the same as for the HOBr reactions
       CALL Gam_HOI_Cld(                                                 &
             H, gammaLiq,                                                &
             H%H_conc_lCl, H%Cl_conc_Cld, H%Br_conc_Cld,                 &
             H%I_conc_Cld, H%DOM_conc_Cld, H%HSO3_aq, H%SO3_aq,          &
             branchBr, branchCl, branchI, branchHSO3, branchSO3, branchDOM, branchDOMc)
       branchLiq = branchI * H%frac_I_CldC
       !
       ! Compute overall HOI removal rate in cloud
       k = k + CloudHet( H, srMw, gammaLiq, 0.0_dp, branchLiq, 0.0_dp )
       !
!    ENDIF
    !
    ! Now consider HOI uptake by acidic AERIC in clear-sky 
    IF ( H%SSC_is_Acid ) THEN

      ! Uptake probability [1]
       CALL Gam_HOI_Aer( H, gammaAer, H%xRadi(SSC), H%H_conc_SSC,             &
                   H%Cl_conc_SSC, H%Br_conc_SSC, H%I_conc_SSC, H%DOM_conc_SSC, &
                   branchBr, branchCl, branchI, branchDOM, branchDOMc )
       area = H%ClearFr * H%xArea(SSC) * H%f_Acid_SSC
!       ssarea = H%ClearFr * (1.0_dp - H%f_Alk_SSC) * H%xArea(SSC)
       k = k + Ars_L1K( area, H%xRadi(SSC), srMw, gammaAer ) * branchI
    ENDIF

       k = kIIR1Ltd( C(ind_HOI), C(ind_AERIC), k ) ! HOI is limiting, so update k

  END FUNCTION HOIUptkByAERIC


  FUNCTION HOIUptkByDOMSALA( H ) RESULT( k )
    !
    ! Computes the uptake rate [1/s] for the HOI + AERIA = I2 reaction. [ARM]
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
    !
    REAL(dp) :: brIce, gammaIce, dummy
    REAL(dp) :: area, branchLiq, gammaLiq,    gammaAer      
    REAL(dp) :: branchBr, branchCl, branchI, branchDOM, branchDOMc, branchHSO3, branchSO3
    REAL(dp) :: srMw
    !
    k        = 0.0_dp
    branchLiq    = 0.0_dp
    gammaAer = 0.0_dp
    gammaLiq = 0.0_dp
    srMw     = SR_MW(ind_HOI)
    !

    IF ( H%stratBox ) RETURN

!    IF (  .not. H%stratBox ) THEN
       !
       ! HOI + I- rxn probability in tropospheric liquid cloud. Assume same rate constants
       ! for HOI + Br-/Cl-/I- as HOBr + Br-/Cl-/I- because Mossinger & Cox [2001] show that the
       ! gamma values for the HOI reactions is the same as for the HOBr reactions 
       ! [ARM 8/1/2024] added k_HOI_I, and H%I_over_Cl_Cld (kept same as Br), iLiq, H%frac_I_CldA
       CALL Gam_HOI_Cld(                                                 &
             H, gammaLiq,                                                &
             H%H_conc_lCl, H%Cl_conc_Cld, H%Br_conc_Cld,                 &
             H%I_conc_Cld, H%DOM_conc_Cld, H%HSO3_aq, H%SO3_aq,          &
             branchBr, branchCl, branchI, branchHSO3, branchSO3, branchDOM, branchDOMc)
 
       branchLiq = branchDOM * H%frac_DOM_CldA 
       ! Compute overall HOI removal rate in cloud
       k = k + CloudHet( H, srMw, gammaLiq, 0.0_dp, branchLiq, 0.0_dp )
       !
!    ENDIF
    !
    ! Now consider HOI uptake by acidic AERIA in clear-sky
    IF ( H%SSA_is_Acid ) THEN

       ! Uptake probability [1]
       CALL Gam_HOI_Aer( H, gammaAer, H%aClRadi, H%H_conc_SSA,                 &
                   H%Cl_conc_SSA, H%Br_conc_SSA, H%I_conc_SSA, H%DOM_conc_SSA, &
                   branchBr, branchCl, branchI, branchDOM, branchDOMc          )
       ! Uptake rate [1/s]
       !assume 10% coarse mode SSC is DOM Pechtyl et al. 2006
       !areaDOM = H%ClearFr * 0.10_dp * (H%xArea(SSA)+ H%xArea(SUL)) 
       !areaDOM = H%ClearFr * (H%xArea(SSA)+ H%xArea(SUL)) 
       area = H%ClearFr * H%aClArea * H%f_Acid_SSA 
!       ssarea = H%ClearFr * (1.0_dp - H%f_Alk_SSA) * H%xArea(SSA)
!       k = 0.15_dp * IuptkBySALA1stOrd( srMw, gamma, H )
       k = k + Ars_L1K(area, H%xRadi(SSA), srMw, gammaAer ) * branchDOM
    ENDIF
       k = kIIR1Ltd( C(ind_HOI), C(ind_MOPI), k ) ! HOI is limiting, so update k
       !k = kIIR1Ltd( C(ind_HOI), C(ind_DOMSALA), k ) ! HOI is limiting, so update k

  END FUNCTION HOIUptkByDOMSALA

  FUNCTION HOIUptkByDOMSALC( H ) RESULT( k )
    !
    ! Computes the uptake rate [1/s] for the HOI + AERIA reaction.
    ! [ARM 8/1/2024] added k_HOI_I, iLiq,H%I_over_Cl_Cld
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
    !
    REAL(dp) :: brIce, gammaIce, dummy
    REAL(dp) :: area, branchLiq, gammaLiq,    gammaAer      
    REAL(dp) :: branchBr, branchCl, branchI, branchDOM, branchDOMc, branchHSO3, branchSO3
    REAL(dp) :: srMw
    !
    k        = 0.0_dp
    branchLiq    = 0.0_dp
    gammaAer = 0.0_dp
    gammaLiq = 0.0_dp
    srMw     = SR_MW(ind_HOI)
    !

    IF ( H%stratBox ) RETURN

!    IF (  .not. H%stratBox ) THEN
       !
       ! HOI + DOM rxn probability in tropospheric liquid cloud.  Assume same rate constants
       ! for HOI + Br-/Cl-/I- as HOBr + Br-/Cl-/I- because Mossinger & Cox [2001] show that the
       ! gamma values for the HOI reactions is the same as for the HOBr reactions
       CALL Gam_HOI_Cld(                                                 &
             H, gammaLiq,                                                &
             H%H_conc_lCl, H%Cl_conc_Cld, H%Br_conc_Cld,                 &
             H%I_conc_Cld, H%DOM_conc_Cld, H%HSO3_aq, H%SO3_aq,          &
             branchBr, branchCl, branchI, branchHSO3, branchSO3, branchDOM, branchDOMc)
       branchLiq = branchDOMc * H%frac_DOM_CldC
       !
       ! Compute overall HOI removal rate in cloud
       k = k + CloudHet( H, srMw, gammaLiq, 0.0_dp, branchLiq, 0.0_dp )
       !
!    ENDIF
    !
    ! Now consider HOI uptake by acidic AERIC in clear-sky 
    IF ( H%SSC_is_Acid ) THEN

      ! Uptake probability [1]
    CALL Gam_HOI_Aer( H, gammaAer, H%xRadi(SSC), H%H_conc_SSC,             &
        H%Cl_conc_SSC, H%Br_conc_SSC, H%I_conc_SSC, H%DOM_conc_SSC, &
       branchBr, branchCl, branchI, branchDOM,branchDOMc )
       !assume 10% coarse mode SSC is DOM Pechtyl et al. 2006
       area = H%ClearFr * H%xArea(SSC) * H%f_Acid_SSC
       k = k + Ars_L1K(area, H%xRadi(SSA), srMw, gammaAer ) * branchDOMc
!       ssarea = H%ClearFr * (1.0_dp - H%f_Alk_SSC) * H%xArea(SSC)
      !1st ordk = k + Ars_L1K( area , H%xRadi(SSC), srMw, gammaAer ) * branchDOMc
    ENDIF
      k = kIIR1Ltd( C(ind_HOI), C(ind_MOPIc), k ) ! HOI is limiting, so update k


  END FUNCTION HOIUptkByDOMSALC




  FUNCTION HOIUptkByHSO3m( H ) RESULT( k )
    !
    ! Computes the uptake rate [1/s] for the HOI + HSO3(-) reaction.
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
    !
    REAL(dp) :: branchLiq,   gammaLiq     
    REAL(dp) :: branchBr, branchCl, branchI, branchDOM, branchDOMc, branchHSO3, branchSO3
    REAL(dp) :: srMw

    !
    k        = 0.0_dp
    branchLiq    = 0.0_dp
    gammaLiq = 0.0_dp
    srMw     = SR_MW(ind_HOI)
    !
    IF ( .not. H%stratBox ) THEN
       !
       ! HOI + HBr rxn probability in tropospheric liquid cloud  [ARM] 2024/08/01

       CALL Gam_HOI_Cld(                                                 &
             H, gammaLiq,                                                &
             H%H_conc_lCl, H%Cl_conc_Cld, H%Br_conc_Cld,                 &
             H%I_conc_Cld, H%DOM_conc_Cld, H%HSO3_aq, H%SO3_aq,          &
             branchBr, branchCl, branchI, branchHSO3, branchSO3, branchDOM, branchDOMc)  
       !
       ! Branching ratio for liquid path of HOI + HSO3- in cloud
       branchLiq = branchHSO3 * H%frac_HSO3_aq
       !
       ! Compute overall HOI removal rate in cloud
       k = k + CloudHet( H, srMw, gammaLiq, 0.0_dp, branchLiq, 0.0_dp )
       !
    ENDIF

    ! Assume HOI is limiting, so update the removal rate accordingly
    ! Convert SO2 to HSO3- with the HSO3-/SO2 ratio
    k = kIIR1Ltd( C(ind_HOI), C(ind_SO2), k )
  END FUNCTION HOIUptkByHSO3m

  FUNCTION HOIUptkBySO3mm( H ) RESULT( k )
    !
    ! Computes the uptake rate [1/s] for the HOBr + HSO3(-) reaction.
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
    !
    REAL(dp) :: branchLiq,   gammaLiq     
    REAL(dp) :: branchBr, branchCl, branchI, branchDOM, branchDOMc, branchHSO3, branchSO3
    REAL(dp) :: srMw
    !
    k    = 0.0_dp
    branchLiq    = 0.0_dp
    gammaLiq = 0.0_dp
    srMw = SR_MW(ind_HOI)
    !
    IF ( .not. H%stratBox ) THEN
       !
       ! HOI + SO3-- rxn probability in tropospheric liquid cloud [ARM] 2024/08/01
       CALL Gam_HOI_Cld(                                                             &
             H, gammaLiq,                                                            &
             H%H_conc_lCl, H%Cl_conc_Cld, H%Br_conc_Cld,                             &
             H%I_conc_Cld, H%DOM_conc_Cld, H%HSO3_aq, H%SO3_aq,                      &
             branchBr, branchCl, branchI, branchHSO3, branchSO3, branchDOM, branchDOMc)
       !
       !
       ! Branching ratio for liquid path of HOI + SO3-- in cloud
       branchLiq = branchSO3 * H%frac_SO3_aq
       !
       ! Compute overall HOBr removal rate in cloud
       k = k + CloudHet( H, srMw, gammaLiq, 0.0_dp, branchLiq, 0.0_dp )
       !
    ENDIF

    ! Assume HOI is limiting, so update the removal rate accordingly
    ! Convert SO2 to SO3-- with the SO3--/SO2 ratio
    k = kIIR1Ltd( C(ind_HOI), C(ind_SO2), k )

  END FUNCTION HOIUptkBySO3mm

  !=========================================================================
  ! Hetchem rate-law functions for N2O5
  !=========================================================================

  FUNCTION N2O5uptkByH2O( H ) RESULT( k )
    !
    ! Set heterogenous chemistry rate for N2O5.
    !
    TYPE(HetState), INTENT(INOUT) :: H
    REAL(dp)                      :: k
    !
    REAL(dp) :: Y_ClNO2, Rp, SA, SA_sum, area, gamma, srMw, ktmp
    !
    k    = 0.0_dp
    srMw = SR_MW(ind_N2O5)
    !
    ! Uptake on mineral dust
    gamma = 0.02_dp
    k = k + Ars_L1K( H%ClearFr * H%xArea(DU1), H%xRadi(DU1), gamma, srMw )
    k = k + Ars_L1K( H%ClearFr * H%xArea(DU2), H%xRadi(DU2), gamma, srMw )
    k = k + Ars_L1K( H%ClearFr * H%xArea(DU3), H%xRadi(DU3), gamma, srMw )
    k = k + Ars_L1K( H%ClearFr * H%xArea(DU4), H%xRadi(DU4), gamma, srMw )
    k = k + Ars_L1K( H%ClearFr * H%xArea(DU5), H%xRadi(DU5), gamma, srMw )
    k = k + Ars_L1K( H%ClearFr * H%xArea(DU6), H%xRadi(DU6), gamma, srMw )
    k = k + Ars_L1K( H%ClearFr * H%xArea(DU7), H%xRadi(DU7), gamma, srMw )
    !
    ! Uptake on tropospheric sulfate
    ! Reduce the rate of the HNO3 pathway in accordinace with
    ! the ClNO2 yield on SNA + ORG aerosol
    ! Reduce ClNO2 yield by 75% (cf McDuffie et al, JGR, 2018)
    CALL N2O5_InorgOrg(                                                      &
         H,           H%AClVol,  H%xVol(ORC), H%xH2O(SUL),                   &
         H%xH2O(ORC), H%AClRadi, C(ind_NIT), C(ind_SALACL),                  &
         gamma,       Y_ClNO2,   Rp,         SA                             )
    !
    ktmp = Ars_L1K( H%ClearFr * SA, Rp, gamma, srMw )
    k = k + ktmp - ( ktmp * Y_ClNO2 * 0.25_dp )
    !
    ! Uptake on black carbon
    gamma = 0.005_dp
    k = k + Ars_L1K( H%ClearFr * H%xArea(BKC), H%xRadi(BKC), gamma, srMw )
    !
    ! Uptake on coarse sea salt (aerosol type #12)
    ! Reduce the rate of this HNO3 pathway in accordance with the yield
    CALL N2O5_InorgOrg(                                                     &
         H,      H%xVol(SSC),  0.0_dp,      H%xH2O(SSC),                    &
         0.0_dp, H%xRadi(SSC), C(ind_NITs), C(ind_SALCCL),                  &
         gamma,  Y_ClNO2,      Rp,          SA                             )
    !
    ktmp = Ars_L1k( H%ClearFr * SA, Rp, gamma, srMw )
    k    = k + ktmp - ( ktmp * Y_ClNO2 )
    !
    ! Uptake on stratopsheric liquid aerosol
    k = k + H%xArea(SLA) * H%KHETI_SLA(N2O5_plus_H2O)
    !
    ! Uptake on irregular ice cloud
    gamma = 0.02_dp                           ! Ice
    IF ( H%natSurface ) gamma = 4.0e-4_dp    ! NAT
    k = k + Ars_L1K( H%ClearFr * H%xArea(IIC), H%xRadi(IIC), gamma, srMw )

    ! Assume N2O5 is limiting, so update the removal rate accordingly
    k = kIIR1Ltd( C(ind_N2O5), C(ind_H2O), k )
  END FUNCTION N2O5uptkByH2O

  FUNCTION N2O5uptkBySALACl( H ) RESULT( k )
    !
    ! Computes uptake rate of N2O5 on Cl- in fine sea salt.
    ! This reaction follows the N2O5 + Cl- channel.
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! Rxn rate [1/s]
    REAL(dp) :: gamma, Y_ClNO2, Rp, SA           ! local vars
    !
    ! Exit if in the stratosphere
    k = 0.0_dp
    IF ( H%stratBox ) RETURN
    !
    ! Properties of inorganic (SNA) sea salt coated with organics
    CALL N2O5_InorgOrg(                                                      &
         H,           H%AClVol,  H%xVol(ORC), H%xH2O(SUL),                   &
         H%xH2O(ORC), H%aClRadi, C(ind_NIT),  C(ind_SALACL),                 &
         gamma,       Y_ClNO2,   Rp,          SA                            )
    !
    ! Total loss rate of N2O5 (kN2O5) on SNA+ORG+SSA aerosol.
    ! Reduce ClNO2 production yield on fine inorganic+organic
    ! aerosol by 75% (cf. McDuffie et al, JGR, 2018).
    k = Ars_L1K( H%ClearFr * SA, Rp, gamma, SR_MW(ind_N2O5)                 )
    k = k * Y_ClNO2 * 0.25_dp
    !
    ! Assume N2O5 is limiting, so update the removal rate accordingly
    k = kIIR1Ltd( C(ind_N2O5), C(ind_SALACL), k )
  END FUNCTION N2O5uptkBySALACl

  FUNCTION N2O5uptkBySALCCl( H ) RESULT( k )
    !
    ! Computes uptake rate of N2O5 on Cl- in coarse sea salt.
    ! This reaction follows the N2O5 + Cl- channel.
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! Rxn rate [1/s]
    REAL(dp) :: gamma, Y_ClNO2, Rp, SA           ! local vars
    !
    ! Exit if in the stratosphere
    k = 0.0_dp
    IF ( H%stratBox ) RETURN
    !
    ! Properties of inorganic (SNA) sea salt coated with organics
    CALL N2O5_InorgOrg(                                                      &
         H,      H%xVol(SSC),  0.0_dp,      H%xH2O(SSC),                     &
         0.0_dp, H%xRadi(SSC), C(ind_NITs), C(ind_SALCCL),                   &
         gamma,  Y_ClNO2,      Rp,          SA                              )
    !
    ! Total loss rate of N2O5 (kN2O5) on SNA+ORG+SSA aerosol
    k = Ars_L1k( H%ClearFr * SA, Rp, gamma, SR_MW(ind_N2O5) )
    k = k * Y_ClNO2
    !
    ! Assume N2O5 is limiting, so update the removal rate accordingly
    k = kIIR1Ltd( C(ind_N2O5), C(ind_SALCCL), k )
  END FUNCTION N2O5uptkBySALCCl

  SUBROUTINE N2O5_InorgOrg( H,      volInorg, volOrg, H2Oinorg,              &
                            H2Oorg, Rcore,    NIT,    Cl,                    &
                            gamma,  Y_ClNO2,  rp,     areaTotal             )
    !
    ! Computes the GAMMA reaction probability for N2O5 loss in inorganic
    ! (sulfate-nitrate-ammonium-sea salt) aerosols with organic coatings,
    ! based on the recommendation of McDuffie (2018) JGR.
    ! The inorganic core is based on Bertram and Thornton ACP (2009).
    !
    TYPE(HetState), INTENT(IN) :: H    ! HetState Object
    REAL(dp), INTENT(IN)  :: volInorg  ! vol of wet inorg aerosol core  [cm3/cm3]
    REAL(dp), INTENT(IN)  :: volOrg    ! vol of wet org aerosol coating [cm3/cm3]
    REAL(dp), INTENT(IN)  :: H2Oinorg  ! vol of H2O in inorg core [cm3/cm3]
    REAL(dp), INTENT(IN)  :: H2Oorg    ! vol of H2O in org coating [cm3/cm3]
    REAL(dp), INTENT(IN)  :: Rcore     ! radius of inorg core [cm]
    REAL(dp), INTENT(IN)  :: NIT       ! aer nitrate conc [molec/cm3]
    REAL(dp), INTENT(IN)  :: Cl        ! aer chloride conc [molecule/cm3]
    REAL(dp), INTENT(OUT) :: gamma     ! [1]
    REAL(dp), INTENT(OUT) :: Y_ClNO2   ! [1]
    REAL(dp), INTENT(OUT) :: rp        ! [cm]
    REAL(dp), INTENT(OUT) :: areaTotal ! [cm2/cm3]
    !
    ! Parameters from Bertram and Thornton (2009) ACP and McDuffie 2018 JGR
    REAL(dp), PARAMETER   :: KH    = 5.1e+1_dp   !unitless
    REAL(dp), PARAMETER   :: k3k2b = 4.0e-2_dp   !unitless
    REAL(dp), PARAMETER   :: beta  = 1.15e+6_dp  ![s-1]
    REAL(dp), PARAMETER   :: delta = 1.3e-1_dp   ![M-1]

    ! Organic Parameters from Antilla et al., 2006 and Riemer et al., 2009
    REAL(dp), PARAMETER   :: Haq  = 5e+3_dp ! Henry coef [mol/m3/atm], Antilla
    REAL(dp), PARAMETER   :: Daq  = 1e-9_dp ! Aq diff coef [m2/s], Riemer
    REAL(dp), PARAMETER   :: ONE_THIRD = 1.0_dp / 3.0_dp
    !
    REAL(dp) :: k2f,      A,        speed,       gamma_core, gamma_coat
    REAL(dp) :: volTotal, H2Ototal, volRatioDry, l,          eps
    REAL(dp) :: OCratio,  M_H2O,    M_NIT,       M_Cl,       M_N2O5

    !------------------------------------------------------------------------
    ! Concentrations, thickness, etc.
    !------------------------------------------------------------------------

    ! Total volume (organic + inorganic), cm3(aerosol)/cm3(air)
    volTotal = volInorg + volOrg

    ! Total H2O (organic + inorganic), cm3(H2O)/cm3(air)
    H2Ototal = H2Oinorg + H2Oorg

    ! Ratio of inorganic to total (organic+inorganic) volumes when dry, unitless
    volRatioDry = SafeDiv( MAX( volInorg - H2Oinorg, 0.0_dp ),               &
                           MAX( volTotal - H2Ototal, 0.0_dp ), 0.0_dp       )

    ! Particle radius, cm
    ! Derived from spherical geometry
    ! [note: The radius and surface area of a wet particle are
    ! properly calculated from the wet volume volume ratio (including water).
    ! We use the dry volume ratio here because McDuffie et al. (2018) fitted
    ! the N2O5 gamma parameters to field data in a model using the
    ! dry ratio. cdholmes 7/22/2019]
    Rp = SafeDiv( Rcore, volRatioDry**ONE_THIRD, Rcore )

    ! Coating thickness, cm
    l = Rp - Rcore

    ! mean molecular speed [m s-1]
    ! sqrt( 8RT / (pi M) )
    M_N2O5  = MW(ind_N2O5) * 1.0e-3_dp
    speed = SQRT( EIGHT_RSTARG_T / ( H%PI * M_N2O5 ) )

    ! Concentrations [mol/L]
    M_H2O = H2Ototal / 18e+0_dp / volTotal * 1000.0_dp   ! H2O
    M_NIT = NIT / volTotal / H%AVO * 1000.0_dp             ! Nitrate
    M_Cl  = Cl  / volTotal / H%AVO * 1000.0_dp             ! Chloride

    !------------------------------------------------------------------------
    ! Gamma for the organic shell (cf McDuffie (2018) JGR)
    !------------------------------------------------------------------------

    !O:C ratio from Eq. 10 of Canagaratna et al., 2015 (ACP)
    ! Take average OM/OC ratio from /GeosCore/aerosol_mod.F90
    OCratio = ((( H%OMOC_POA + H%OMOC_OPOA ) / 2.0_dp ) - 1.17_dp ) / 1.29_dp

    ! organic scaling factor (eps(Haq*Daq) = Horg*Dorg)
    ! from McDuffie (2018) JGR
    eps = 1.5e-1_dp * OCratio + 1.6e-3_dp * RELHUM

    ! Gamma for coating
    ! [Rcore, Rp, and l converted cm -> m here]
    IF ( l <= 0.0e+0_dp ) THEN
       gamma_coat = 0.0_dp
    ELSE
       gamma_coat =                                                          &
        ( FOUR_RGASLATM_T * 1.0e-3_dp * eps * Haq * Daq * Rcore /100.0_dp )/ &
        ( speed * l/100.0_dp * Rp/100.0_dp                                )
    ENDIF

    ! Total particle surface area, cm2/cm3
    areaTotal = 3.0_dp * volTotal / Rp

    !------------------------------------------------------------------------
    ! Gamma for the inorganic core
    ! Implements recommendations by McDuffie (2018) JGR,
    ! following the general approach from Bertram and Thornton ACP (2009).
    !------------------------------------------------------------------------

    ! Select dry or deliquesed aerosol based on molar concentration of H2O
    IF ( M_H2O < 0.1_dp ) THEN

       ! When H2O is nearly zero, use dry aerosol value
       gamma_core = 0.005_dp

    ELSE

       ! mean molecular speed [cm/s]
       speed = speed * 1e+2_dp

       ! A factor from Bertram and Thornton (2009), s
       ! Their paper suggested an approximated value of A = 3.2D-8
       A = ( ( 4.0_dp * volTotal ) / ( speed * areaTotal ) ) * KH

       ! Cap A at 3.2D-8 to prevent high gamma values when vol/area is high.
       ! See Github issue: https://github.com/geoschem/geos-chem/issues/907
       A = MIN( A, 3.2e-8_dp )

       ! k2f - reaction rate constant of N2O5 with H2O
       ! From McDuffie (2018): k2f = 2.14D5 * H2O
       ! This linear water dependence is not accurate at large
       ! (>20 M) aerosol water concentrations. Therefore, k2f is
       ! calculated following Bertram and Thornton ACP (2009).
       ! Eq 11 from Bertram and Thronton (2009):
       ! Modified to avoid underflow when exp(-delta*H2O) ~1
       IF ( delta * M_H2O < 1e-2_dp ) THEN
          k2f = beta * ( delta * M_H2O )
       ELSE
          k2f = beta * ( 1e+0_dp - exp( -delta * M_H2O ) )
       ENDIF

       ! Eq 12 from Bertram and Thornton (2009)
       ! Use safe_div to avoid overflow when NIT ~ 0
       gamma_core = A * k2f * &
        (1.0_dp - 1.0_dp / (1.0_dp + SafeDiv(k3k2b*M_H2O, M_NIT, 1.0e+30_dp)))
    ENDIF

    !------------------------------------------------------------------------
    ! Gamma for overall uptake
    !------------------------------------------------------------------------
    IF ( gamma_coat <= 0.0_dp ) THEN
       gamma = gamma_core
    ELSE IF ( gamma_core <= 0.0_dp ) THEN
       gamma = 0.0_dp
    ELSE
       gamma = 1.0_dp / ( ( 1.0_dp/gamma_core ) + ( 1.0_dp/gamma_coat )      )
    ENDIF

    !------------------------------------------------------------------------
    ! ClNO2 yield
    !------------------------------------------------------------------------

    ! Calculate the ClNO2 yield following Bertram and Thornton 2009 ACP
    Y_ClNO2 = ClNO2_BT( M_Cl, M_H2O )
  END SUBROUTINE N2O5_InorgOrg

  FUNCTION ClNO2_BT( Cl, H2O ) RESULT( phi )
    !
    ! Computes the PHI production yield of ClNO2 from N2O5 loss
    ! in sulfate-nitrate-ammonium (SNA) aerosols based on the
    ! recommendation of Bertram and Thornton (2009) ACP.
    !
    REAL(dp), INTENT(IN) :: Cl, H2O  ! [mol/L]
    REAL(dp)             :: PHI
    REAL(dp), PARAMETER  :: k2k3  = 1.0_dp / 4.5e+2_dp  ! BT 2009
    !
    ! When H2O is nearly zero, assign phi accordingly and exit
    IF ( H2O < 0.1_dp ) THEN
       phi = 0.0_dp
       IF ( Cl > 1e-3_dp ) phi = 1.0_dp
       RETURN
    ENDIF

    ! Eq from Bertram and Thronton (2009); avoid overflow
    phi = 1.0_dp / ( 1.0_dp + k2k3 * SafeDiv( H2O, Cl, 1.0e+30_dp )          )
  END FUNCTION ClNO2_BT

  FUNCTION N2O5uptkByCloud( H ) RESULT( k )
    !
    ! Computes uptake of N2O5 on liquid water cloud.
    !
    TYPE(HetState), INTENT(IN) :: H
    REAL(dp)                   :: gamma, k
    REAL(dp),       PARAMETER  :: const = 0.03_dp / 0.019_dp

    ! Rxn probability is 0.03 at 298 K (JPL, Burkholder et al., 2015).
    ! For temperature dependence, JPL recommends the same as sulfuric acid
    ! aerosol at zero percent H2SO4, which is 0.019 at 298 K.
    ! Then apply constant scale factor (0.03/0.019)
    gamma = const * EXP( -25.5265_dp + 9283.76_dp/TEMP - 851801.0_dp/TEMP**2)
    !
    ! Removal rate of N2O5 in liquid water cloud
    k = CloudHet( H, SR_MW(ind_N2O5), gamma, 0.02_dp, 1.0_dp, 1.0_dp        )
  END FUNCTION N2O5uptkByCloud

  FUNCTION N2O5uptkByStratHCl( H ) RESULT( k )
    !
    ! Sets heterogenous chemistry rate for N2O5(g) + HCl(l,s)
    ! in polar stratospheric clouds and on tropospheric sulfate aerosol.
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: gamma, k       ! Rxn prob [1], Rxn rate [1/s]
    !
    k = 0.0_dp
    !
    IF ( H%stratBox ) THEN
       !
       ! Uptake on stratospheric liquid aerosol
       k = k + ( H%xArea(SLA) * H%KHETI_SLA(N2O5_plus_HCl)                  )
       !
       ! Uptake on irregular ice cloud
       gamma = 0.03_dp                         ! Ice
       IF ( H%natSurface ) gamma = 0.003_dp   ! NAT
       k = k + Ars_L1K( H%xArea(IIC), H%xRadi(IIC), gamma, SR_MW(ind_N2O5)  )
    ENDIF

    ! Assume N2O5 is limiting, so update the removal rate accordingly
    k = kIIR1Ltd( C(ind_N2O5), C(ind_HCl), k )
  END FUNCTION N2O5uptkByStratHCl

  !=========================================================================
  ! Rate-law functions for NO2 and NO3
  !=========================================================================

  FUNCTION NO2uptk1stOrdAndCloud( H ) RESULT( k )
    !
    ! Computes the reaction rate [1/s] for 1st-order uptake of NO2.
    !
    TYPE(HetState), INTENT(IN) :: H              ! HetChem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
    REAL(dp)                   :: gamma, srMw    ! local vars
    !
    k    = 0.0_dp
    srMw = SR_MW(ind_NO2)
    !
    ! Uptake by mineral dust (aerosol types 1-7)
    gamma = 1.0e-8_dp
    k = k + Ars_L1k( H%xArea(DU1), H%xRadi(DU1), gamma, srMw )
    k = k + Ars_L1k( H%xArea(DU2), H%xRadi(DU2), gamma, srMw )
    k = k + Ars_L1k( H%xArea(DU3), H%xRadi(DU3), gamma, srMw )
    k = k + Ars_L1k( H%xArea(DU4), H%xRadi(DU4), gamma, srMw )
    k = k + Ars_L1k( H%xArea(DU5), H%xRadi(DU5), gamma, srMw )
    k = k + Ars_L1k( H%xArea(DU6), H%xRadi(DU6), gamma, srMw )
    k = k + Ars_L1k( H%xArea(DU7), H%xRadi(DU7), gamma, srMw )
    !
    ! Uptake by tropospheric sulfate (aerosol type 8)
    gamma = 5e-6_dp
    k = k + Ars_L1k( H%xArea(SUL), H%xRadi(SUL), gamma, srMw )
    !
    ! Uptake by black carbon (aerosol type 9)
    gamma = 1e-4_dp
    k = k + Ars_L1k( H%xArea(BKC), H%xRadi(BKC), gamma, srMw )
    !
    ! Uptake by organic carbon (aerosol type 10)
    gamma = 1e-6_dp
    k = k + Ars_L1k( H%xArea(ORC), H%xRadi(ORC), gamma, srMw )
    !
    ! Uptake by fine & coarse sea salt (aerosol types 11-12)
    IF ( relhum < 40.0_dp ) THEN
       gamma = 1.0e-8_dp
    ELSE IF ( relhum > 70.0_dp ) THEN
       gamma = 1.0e-4_dp
    ELSE
       gamma = 1.0e-8_dp + (1e-4_dp - 1e-8_dp) * (relhum - 40.0_dp)/30.0_dp
    ENDIF
    k = k + Ars_L1k( H%xArea(SSA), H%xRadi(SSA), gamma, srMw )
    k = k + Ars_L1k( H%xArea(SSC), H%xRadi(SSC), gamma, srMw )
    !
    ! Uptake by stratospheric sulfate (aerosol type 13)
    ! and by irregular ice cloud (aerosol type 14)
    gamma = 1.0e-4_dp
    k = k + Ars_L1k( H%xArea(SLA), H%xRadi(SLA), gamma, srMw )
    k = k + Ars_L1k( H%xArea(IIC), H%xRadi(IIC), gamma, srMw )

    ! Uptake of NO2 in cloud (liquid branch only)
    k = k + CloudHet( H, SR_MW(ind_NO2), 1.0e-8_dp, 0.0_dp, 1.0_dp, 0.0_dp )
  END FUNCTION NO2uptk1stOrdAndCloud

  FUNCTION Gam_NO3( aArea, aRadi, aWater, C_X, H ) RESULT( gamma )
    !
    ! Calculates reactive uptake coef. for NO3 on salts and water
    !
    REAL(dp),       INTENT(IN) :: aArea, aRadi, aWater, C_X
    TYPE(Hetstate), INTENT(IN) :: H
    !
    REAL(dp)            :: gamma
    REAL(dp)            :: M_X, k_tot, H_X,    cavg
    REAL(dp)            :: gb,  l_r,   WaterC, Vol, corr
    REAL(dp), PARAMETER :: INV_AB = 1.0_dp / 1.3e-2_dp
    !
    Vol      = aArea * aRadi * 1.0e-3_dp / 3.0_dp       ! L/cm3 air
    WaterC   = aWater / 18.0e+12_dp / Vol               ! mol/L aerosol
    !
    ! Thermal velocity [cm/s]
    M_X      = MW(ind_NO3) * 1.0e-3_dp                  ! NO3 mol wt kg/mol
    cavg     = SQRT( EIGHT_RSTARG_T / ( H%Pi * M_X ) ) * 1.0e2_dp
    !
    k_tot    = ( 2.76e+6_dp * C_X ) + ( 23.0_dp * WaterC )
    !
    ! Compute reactive uptake coefficient [1], but prevent div by zero
    gamma   = 0.0_dp
    IF ( k_tot > 0.0_dp ) THEN
       H_X   = 0.6_dp * CON_ATM_BAR            ! M/bar
       l_r   = SQRT( 1.0e-5_dp / k_tot )       ! diff const = 1e-5 for NO3
       !
       gb    = FOUR_R_T * H_X * l_r * k_tot / cavg
       corr  = Reactodiff_Corr( aRadi, l_r )
       gb    = gb * corr
       !
       gamma = 1.0_dp / ( INV_AB + 1.0_dp / gb )
    ENDIF
  END FUNCTION Gam_NO3

  FUNCTION NO3uptk1stOrdAndCloud( H ) RESULT( k )
    !
    ! Computes reaction rate [1/s] for 1st-order uptake of NO3
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
    REAL(dp)                   :: gamma, srMw    ! local vars
    !
    k    = 0.0_dp
    srMw = SR_MW(ind_NO3)
    !
    ! Uptake by mineral dust bins 1-7
    gamma = 0.01_dp
    k = k + Ars_L1k( H%xArea(DU1), H%xRadi(DU1), gamma, srMw )
    k = k + Ars_L1k( H%xArea(DU2), H%xRadi(DU2), gamma, srMw )
    k = k + Ars_L1k( H%xArea(DU3), H%xRadi(DU3), gamma, srMw )
    k = k + Ars_L1k( H%xArea(DU4), H%xRadi(DU4), gamma, srMw )
    k = k + Ars_L1k( H%xArea(DU5), H%xRadi(DU5), gamma, srMw )
    k = k + Ars_L1k( H%xArea(DU6), H%xRadi(DU6), gamma, srMw )
    k = k + Ars_L1k( H%xArea(DU7), H%xRadi(DU7), gamma, srMw )
    !
    ! Uptake by black carbon
    IF ( relhum < 50.0_dp ) THEN
       gamma = 2.0e-4_dp
    ELSE
       gamma = 1.0e-3_dp
    ENDIF
    k = k + Ars_L1k( H%xArea(BKC), H%xRadi(BKC), gamma, srMw )
    !
    ! Uptake by organic carbon
    gamma = 0.005_dp
    k = k + Ars_L1k( H%xArea(ORC), H%xRadi(ORC), gamma, srMw )
    !
    ! Uptake by stratospheric sulfate liquid aerosol
    ! and by irregular ice cloud
    gamma = 0.1_dp
    k = k + Ars_L1k( H%xArea(SLA), H%xRadi(SLA), gamma, srMw )
    k = k + Ars_L1k( H%xArea(IIC), H%xRadi(IIC), gamma, srMw )

    ! Uptake of NO3 in cloud (liquid and ice branches)
    k = k + CloudHet( H, SR_MW(ind_NO3), 0.002_dp, 0.001_dp, 1.0_dp, 1.0_dp )
  END FUNCTION NO3uptk1stOrdAndCloud

  FUNCTION NO3hypsisClonSALA( H ) RESULT( k )
    !
    ! Computes the NO3(g) hypsis rate [1/s]  for Cl-
    ! reacting on surface of fine sea-salt aerosol (SALA).
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
    REAL(dp) :: area, conc, gamma, radi, water   ! local vars
    !
    ! Compute reactive uptake coefficient [1]
    area  = H%aClArea
    radi  = H%aClRadi
    water = H%aWater(SS_FINE)
    conc  = H%Cl_conc_SSA
    gamma = Gam_NO3( area, radi, water, conc, H ) * 0.01_dp
    !
    ! Reaction rate for surface of aerosol [1/s]
    area  = H%ClearFr * area
    k     = Ars_L1k( area, radi, gamma, SR_MW(ind_NO3) )
  END FUNCTION NO3hypsisClonSALA

  FUNCTION NO3hypsisClonSALC( H ) RESULT( k )
    !
    ! Computes the NO3(g) hypsis rate [1/s]  for Cl-
    ! reacting on surface of coarse sea-salt aerosol (SALC).
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
    REAL(dp) :: area, conc, gamma, radi, water   ! local vars
    !
    ! Compute reactive uptake coefficient [1]
    area  = H%xArea(SSC)
    radi  = H%xRadi(SSC)
    water = H%aWater(SS_COARSE)
    conc  = H%Cl_conc_SSC
    gamma = Gam_NO3( area, radi, water, conc, H ) * 0.01_dp
    !
    ! Reaction rate for surface of aerosol [1/s]
    area  = H%ClearFr * area
    k     = Ars_L1k( area, radi, gamma, SR_MW(ind_NO3) )
  END FUNCTION NO3hypsisClonSALC

  !=========================================================================
  ! Hetchem rate-law functions for O3
  !=========================================================================

  FUNCTION O3uptkByBrInTropCloud(H, Br_branch, branchBr, branchI) RESULT(k)
    TYPE(HetState), INTENT(IN) :: H
    REAL(dp),       INTENT(IN) :: Br_branch
    REAL(dp),       INTENT(OUT):: branchBr, branchI  ! OUTPUT arguments
    REAL(dp)                   :: k, gamma

    k = 0.0_dp
    IF (H%stratBox) RETURN

    ! Gamma_O3 sets branchBr and branchI
    gamma = Gamma_O3(H, H%rLiq, H%Br_conc_Cld, H%I_conc_Cld, branchBr, branchI)
    k     = CloudHet(H, SR_MW(ind_O3), gamma, 0.0_dp, Br_branch, 0.0_dp)
  END FUNCTION O3uptkByBrInTropCloud


  FUNCTION O3uptkByHBr(H) RESULT(k)
    TYPE(HetState), INTENT(IN) :: H
    REAL(dp)                   :: k
    REAL(dp)                   :: branchBr, branchI  ! local output variables

    ! O3 + HBr uptake rate (gas-phase path), in trop cloud
    k = O3uptkByBrInTropCloud(H, H%frac_Br_CldG, branchBr, branchI)

    ! Assume OH is limiting, so update the removal rate accordingly
    k = kIIR1Ltd(C(ind_O3), C(ind_HBr), k)
  END FUNCTION O3uptkByHBr

  FUNCTION O3uptkByBrSALA( H ) RESULT( k )
    !
    ! Computes the uptake rate of O3 + Br- (in tropospheric
    ! cloud) and on acidic fine sea salt (in clear sky).
    !
    TYPE(HetState), INTENT(IN) :: H
    REAL(dp)                   :: k, area, gamma
    REAL(dp)                   :: branchBr, branchI   

    ! Exit if in the stratosphere
    k = 0.0_dp
    IF ( H%stratBox ) RETURN
    !
    ! O3 + Br- uptake by acidic fine sea salt, in trop cloud
    k = k + O3uptkByBrInTropCloud(H, H%frac_Br_CldA,branchBr, branchI)
    !
    ! O3 + Br- uptake on acidic fine sea-salt, clear sky
    IF (H%SSA_is_Acid) THEN
       area  = H%ClearFr * H%aClArea * H%f_Acid_SSA
       gamma = Gamma_O3(H, H%rLiq, H%Br_conc_Cld, H%I_conc_Cld, branchBr, branchI)
       k     = k + Ars_L1K(area, H%aClRadi, gamma, SR_MW(ind_O3))    
    ENDIF
    ! Assume OH is limiting, so update the removal rate accordingly
    k = kIIR1Ltd( C(ind_O3), C(ind_BrSALA), k )
  END FUNCTION O3uptkByBrSALA

  FUNCTION O3uptkByBrSALC( H ) RESULT( k )
    !
    ! Computes the uptake rate of O3 + Br- (in tropospheric
    ! cloud) and on acidic fine sea salt (in clear sky).
    !
    TYPE(HetState), INTENT(IN) :: H
    REAL(dp)                   :: k, area, gamma
    REAL(dp)                   :: branchBr, branchI   
    ! Exit if in the stratosphere
    k = 0.0_dp
    IF ( H%stratBox ) RETURN
    !
    ! O3 + Br- uptake by acidic fine sea salt, in trop cloud
    k = k + O3uptkByBrInTropCloud(H, H%frac_Br_CldC, branchBr, branchI)
    !
    ! O3 + Br- uptake on acidic fine sea-salt, clear sky
    IF (H%SSA_is_Acid) THEN
       area  = H%ClearFr * H%aClArea * H%f_Acid_SSA
       gamma = Gamma_O3(H, H%rLiq, H%Br_conc_Cld, H%I_conc_Cld, branchBr, branchI)
       k     = k + Ars_L1K(area, H%aClRadi, gamma, SR_MW(ind_O3))    
    ENDIF
    ! Assume OH is limiting, so update the removal rate accordingly
    k = kIIR1Ltd( C(ind_O3), C(ind_BrSALC), k )
  END FUNCTION O3uptkByBrSALC




  FUNCTION O3uptkByIInTropCloud(H, I_branch, branchBr, branchI) RESULT(k)
    TYPE(HetState), INTENT(IN) :: H
    REAL(dp),       INTENT(IN) :: I_branch
    REAL(dp),       INTENT(OUT):: branchBr, branchI  ! OUTPUT arguments
    REAL(dp)                   :: k, gamma

    k = 0.0_dp
    IF (H%stratBox) RETURN

    ! Gamma_O3 sets branchBr and branchI
    gamma = Gamma_O3(H, H%rLiq, H%Br_conc_Cld, H%I_conc_Cld, branchBr, branchI)
    k = CloudHet(H, SR_MW(ind_O3), gamma, 0.0_dp, I_branch, 0.0_dp)
  END FUNCTION O3uptkByIInTropCloud


  FUNCTION O3uptkByHI(H) RESULT(k)
    TYPE(HetState), INTENT(IN) :: H
    REAL(dp)                   :: k
    REAL(dp)                   :: branchBr, branchI  ! local output variables

    ! O3 + HBr uptake rate (gas-phase path), in trop cloud
    k = O3uptkByBrInTropCloud(H, H%frac_I_CldG, branchBr, branchI)

    ! Assume OH is limiting, so update the removal rate accordingly
    k = kIIR1Ltd(C(ind_O3), C(ind_HI), k)
  END FUNCTION O3uptkByHI

  FUNCTION O3uptkByAERIA( H ) RESULT( k )
    !
    ! Computes the uptake rate of O3 + I- (in tropospheric
    ! cloud) and on acidic fine sea salt (in clear sky).
    !
    TYPE(HetState), INTENT(IN) :: H
    REAL(dp)                   :: k, area, gamma
    REAL(dp)                   :: branchBr, branchI    !
    ! Exit if in the stratosphere
    k = 0.0_dp
    IF ( H%stratBox ) RETURN
    !
    ! O3 + Br- uptake by acidic fine sea salt, in trop cloud
    k = k + O3uptkByIInTropCloud(H, H%frac_I_CldA, branchBr, branchI)
    !
    ! O3 + AERIA- uptake on acidic fine sea-salt, clear sky
    IF (H%SSA_is_Acid) THEN
       area  = H%ClearFr * H%aClArea * H%f_Acid_SSA
       gamma = Gamma_O3(H, H%rLiq, H%Br_conc_Cld, H%I_conc_Cld, branchBr, branchI)
       k     = k + Ars_L1K(area, H%aClRadi, gamma, SR_MW(ind_O3))    
    ENDIF
    ! Assume OH is limiting, so update the removal rate accordingly
    k = kIIR1Ltd( C(ind_O3), C(ind_AERIA), k )
  END FUNCTION O3uptkByAERIA

  FUNCTION O3uptkByAERIC( H ) RESULT( k )
    !
    ! Computes the uptake rate of O3 + I- (in tropospheric
    ! cloud) and on acidic fine sea salt (in clear sky).
    !
    TYPE(HetState), INTENT(IN) :: H
    REAL(dp)                   :: k, area, gamma
    REAL(dp)                   :: branchBr, branchI    !
    ! Exit if in the stratosphere
    k = 0.0_dp
    IF ( H%stratBox ) RETURN
    !
    ! O3 + Br- uptake by acidic fine sea salt, in trop cloud
    k = k + O3uptkByIInTropCloud(H, H%frac_I_CldC, branchBr, branchI)
    !
    ! O3 + AERIA- uptake on acidic fine sea-salt, clear sky
    IF (H%SSA_is_Acid) THEN
       area  = H%ClearFr * H%aClArea * H%f_Acid_SSA
       gamma = Gamma_O3(H, H%rLiq, H%Br_conc_Cld, H%I_conc_Cld, branchBr, branchI)
       k     = k + Ars_L1K(area, H%aClRadi, gamma, SR_MW(ind_O3))    
    ENDIF
    ! Assume OH is limiting, so update the removal rate accordingly
    k = kIIR1Ltd( C(ind_O3), C(ind_AERIC), k )
  END FUNCTION O3uptkByAERIC

  FUNCTION Gamma_O3( H, Radius, C_Br, C_I, branchBr, branchI ) RESULT( gamma )
  !
  ! Computes reactive uptake coefficient for I? oxidation by O3.
  ! Based on Gamma_O3_Br which branching based on gamma_IONO2.
  ! Author: A. Moon
  !
    TYPE(HetState), INTENT(IN) :: H             ! Hetchem State
    REAL(dp),       INTENT(IN) :: Radius        ! Particle radius [cm]
    REAL(dp),       INTENT(IN) :: C_Br          ! Br? concentration
    REAL(dp),       INTENT(IN) :: C_I           ! I? concentration
    REAL(dp),       INTENT(OUT):: branchBr      ! O3 + Br? branching ratio
    REAL(dp),       INTENT(OUT):: branchI       ! O3 + I? branching ratio
    REAL(dp)                   :: gamma         ! Uptake probability
    ! --- Constants ---
    REAL(dp), PARAMETER :: K0_O3 = 1.1e-2_dp * CON_ATM_BAR   ! Henrys constant for O3
    REAL(dp), PARAMETER :: INV_AB = 1.0_dp / 0.063_dp        ! Inverse mass accommodation coeff
    REAL(dp), PARAMETER :: D_l    = 8.9e-6_dp                ! Diffusion coeff [cm2/s]
    ! --- Local variables ---
    REAL(dp) :: H_X,  M_X, cavg
    REAL(dp) :: k_Br, k_I, k_tot
    REAL(dp) :: gb0, gb_tot
    !
    ! Henry's law constant for O3 (temperature-dependent)
    H_X  = K0_O3 * EXP( 2300.0_dp * ( INV_TEMP - INV_T298 ) )
    !
    ! Thermal velocity [cm/s]
    M_X  = MW(ind_O3) * 1.0e-3_dp
    cavg = SQRT( EIGHT_RSTARG_T / ( H%Pi * M_X ) ) * 100.0_dp
    !
    ! Rate constants [s-1] for O3 + halide
    k_Br = (6.3e+8_dp * EXP( -4.45e+3_dp / TEMP )) * C_Br  ! Sherwen et al. 2016, upper limit
    k_I  = 1.0e+9_dp * C_I                                 ! A. Moon, lower limit
    !k_Br = 1e+2_dp * C_Br                          ! Haag and Hoign�e (1983),lower
    !k_I  = 5.4e+11_dp * C_I                     ! A. Moon, upper limit

    k_tot = k_Br + k_I
    !
    ! Initialize outputs to prevent divide by zero
    gamma    = 0.0_dp
    branchBr = 0.0_dp
    branchI  = 0.0_dp
    !
    ! Compute uptake probability if reactions occur
    IF ( k_tot > 0.0_dp ) THEN
    	!gb0    = FOUR_R_T * 1.2e+5_dp * SQRT( D_l ) / cavg
    	gb_tot = FOUR_R_T * H_X * SQRT( k_tot * D_l ) / cavg ! add H_X here
        !
    	gamma  = 1.0_dp / ( INV_AB + 1.0_dp / gb_tot )
    	!
    	! Branching ratios
    	branchBr = k_Br / k_tot
    	branchI  = k_I  / k_tot
    ENDIF

  END FUNCTION Gamma_O3

  ! OLD gamma_O3_Br
  !FUNCTION Gamma_O3_Br( H, Radius, C_Br ) RESULT( gamma )
    !
    ! Computes reactive uptake coefficient for Br- oxidation by O3.
    !
    !TYPE(HetState), INTENT(IN) :: H             ! Hetchem State
    !REAL(dp),       INTENT(IN) :: radius        ! Radius in cm
    !REAL(dp),       INTENT(IN) :: C_Br          ! Br- concentration
    !REAL(dp)                   :: gamma         ! rxn prob [1]
    !
    !REAL(dp), PARAMETER  :: K0_O3 = 1.1e-2_dp * CON_ATM_BAR ! Henry K0(O3)
    !
    !REAL(dp) :: ab,  gb,     gd,  gs,       cavg,  H_X
    !REAL(dp) :: M_X, KLangC, k_s, C_Br_surf, Nmax,  k_b,   D_l, l_r
    !
    !gamma     = 0.0_dp
    !
    ! If C_Br is zero, gamma is zero
    !IF ( .not. C_Br > 0.0_dp ) RETURN
    !
    ! Henry's law for O3 (use constants for numerical stability)
    !H_X       = K0_O3 * EXP( 2300.0_dp * ( INV_TEMP - INV_T298 ) )
    !
    ! Thermal velocity (cm/s)
    !M_X       = MW(ind_O3) * 1.0e-3_dp
    !cavg      = SQRT( EIGHT_RSTARG_T / ( H%Pi * M_X ) ) * 100.0_dp
    !
    !Nmax      = 3.0e+14_dp  ! #/cm2
    !KLangC    = 1.0e-13_dp !cm3
    !k_s       = 1.0e-16_dp !cm2s-1, from ks*Nmax=0.03s-1
    !
    ! [Br-(surf)] = 3.41E14 cm-2/M * [Br-(bulk)], but not gt Nmax.
    !C_Br_surf = MIN( 3.41e+14_dp * C_Br, Nmax )
    !gs        = ( 4.0_dp * k_s * C_Br_surf * KLangC * Nmax )                   &
    !          / ( cavg * ( 1.0_dp + KLangC * C(ind_O3)  ) )
    !
    !k_b       = 6.3e+8_dp * EXP(-4.45e+3_dp / TEMP )       ! M-1 s-1
    !D_l       = 8.9e-6_dp                                  ! cm2 s-1.
    !
    !l_r    = SQRT( D_l / ( k_b * C_Br ) ) ! cm
    !gb     = FOUR_R_T * H_X * l_r * k_b * C_Br / cavg
    !gb     = gb * ReactoDiff_Corr( Radius, l_r )
    !
    ! Reactive uptake coefficient [1]
    !gamma     = gb + gs
 ! END FUNCTION Gamma_O3_Br

  !=========================================================================
  ! Hetchem rate-law functions for OH
  !=========================================================================

  FUNCTION OHuptkBySALACl( H ) RESULT( k )
    !
    ! Computes uptake rate of OH + Cl on accumulation-mode sea-salt
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: gamma, k       ! rxn prob [1], rxn rate [1/s]
    !
    ! Exit if in the stratosphere
    k = 0.0_dp
    IF ( H%stratBox ) RETURN
    !
    ! Compute uptake; gamma is from cf Knipping & Dabdub, 2002
    gamma = 0.04_dp * H%Cl_conc_SSA
    k = Ars_L1k( H%aClArea, H%aClRadi, gamma, SR_MW(ind_OH) )
    !
    ! Assume OH is limiting, so update the removal rate accordingly
    k = kIIR1Ltd( C(ind_OH), C(ind_SALACL), k )
  END FUNCTION OHuptkBySALACl

  FUNCTION OHuptkBySALCCl( H ) RESULT( k )
    !
    ! Computes uptake rate of OH + Cl on coarse-mode sea-salt
    !
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: gamma, k       ! rxn prob [1], rxn rate [1/s]
    !
    ! Exit if in the stratosphere
    k = 0.0_dp
    IF ( H%stratBox ) RETURN
    !
    ! Compute uptake; gamma is from cf Knipping & Dabdub, 2002
    gamma = 0.04_dp * H%Cl_conc_SSC
    k = Ars_L1k( H%xArea(SSC), H%xRadi(SSC), gamma, SR_MW(ind_OH) )
    !
    ! Assume OH is limiting, so update the removal rate accordingly
    k = kIIR1Ltd( C(ind_OH), C(ind_SALCCL), k )
  END FUNCTION OHuptkBySALCCl

  !=========================================================================
  ! Hetchem rate-law functions for VOC species
  !=========================================================================

  FUNCTION GLYXuptk1stOrd( srMw, H ) RESULT( k )
    !
    ! Computes the reaction rate [1/s] for 1st-order uptake of GLYX.
    ! Only consider inorganic aqueous aerosols with RH > 35%
    ! and use diffe rent uptake for day & night.
    !
    REAL(dp),       INTENT(IN) :: srMw   ! sqrt( mol wt )
    TYPE(HetState), INTENT(IN) :: H      ! Hetchem State
    REAL(dp)                   :: k      ! rxn rate [1/s]
    REAL(dp)                   :: gamma  ! local vars
    !
    k     = 0.0_dp
    gamma = 0.0_dp
    !
    ! Uptake by tropospheric sulfate
    IF ( RELHUM >= CRITRH ) THEN
       IF ( SUNCOS > 0.0_dp ) THEN
          gamma = 4.4e-3_dp   ! cf Liggio et al 2005
       ELSE
          gamma = 8.0e-6_dp   ! F. McNeill, to E. Marais (2015)
       ENDIF
       k = k + Ars_L1k( H%xArea(SUL), H%xRadi(SUL), gamma, srMw )
    ENDIF
  END FUNCTION GLYXuptk1stOrd

  FUNCTION EpoxUptkGamma( srMw, H ) RESULT( gamma )
    !
    ! Gomputes the GAMMA uptake probability for EPOXUPTK hydrolysis to
    ! form 2-methyltetrols (AITET). (eam, 2014).
    !
    ! Calculation is only done for inorganic aqueous phase aerosols.
    ! This calculation uses the parameterization of Gaston et al., EST, 2014.
    ! Redistribution of products (e.g. AITET) to yield organosulfates and
    ! organonitrates is done in SOA_CHEMISTRY in carbon_mod.F.
    ! This is only done for IEPOX and HMML if it's an SOA simulation
    !
    REAL(dp),       INTENT(IN) :: srMw           ! sqrt(mol wt)
    TYPE(HetState), INTENT(IN) :: H              ! HetChem State
    REAL(dp)                   :: gamma          ! Uptake prob [1]
    REAL(dp) :: aervol, kpart, xmms, val1, val2, val3, valtmp ! local vars
    !
    ! Gas-phase diffusion constant [cm2/s]:
    REAL(dp), PARAMETER :: DIFF_N2O5_STD = 1.0e-1_dp
    !
    ! Mass accommodation coefficient [unitless]:
    REAL(dp), PARAMETER :: MACOEFF = 1.0e-1_dp
    REAL(dp), PARAMETER :: K_HPLUS = 3.6e-2_dp
    REAL(dp), PARAMETER :: K_NUC   = 2.0e-4_dp
    REAL(dp), PARAMETER :: K_HSO4  = 7.3e-4_dp
    REAL(dp), PARAMETER :: K_HYDRO = 0.0e+0_dp
    !
    ! Effective Henry's Law constant of IEPOX for reactive uptake to aqueous
    ! aerosols (M/atm).  Eloise Marais (2015/07) reset this to the value from
    ! [Nguyen et al., 2014] in order to accomodate reduction in yields of RIP
    ! (which is the precursor of IEPOX).
    REAL(dp), PARAMETER :: HSTAR_EPOX  = 1.7e+7_dp
    !
    ! Initialize
    gamma  = 0.0_dp
    valTmp = 0.0_dp
    !
    ! Calculate aerosol volume (use formula in aerosol_mod.F):
    aerVol = ( H%xArea(SUL) *  H%xRadi(SUL) ) / 3.0_dp
    !
    ! Calculate mean molecular speed [cm/s]:
    xmms = SQRT( ( 2.117e+8_dp * TEMP ) / ( srMw * srMw ) )
    !
    ! Calculate first-order particle-phase reaction rate:
    ! (assume [H+] = proton activity)
    ! KHYDRO is only important for alkylnitrates (not currently used).
    kPart = ( K_HPLUS * H%H_PLUS                                           ) &
          + ( K_NUC   * H%H_PLUS * ( H%NO3_molal + H%SO4_molal )           ) &
          + ( K_HSO4  * H%HSO4_molal                                       ) &
          + ( K_HYDRO                                                      )
    !
    ! Calculate the first uptake parameterization term:
    val1 = ( H%xRadi(SUL) * xmms ) / ( 4.0_dp * DIFF_N2O5_STD )
    !
    ! Calculate the second uptake parameterization term:
    val2 = ( 1.0_dp / MACOEFF )
    !
    ! Calculate the third uptake parameterization term:
    IF ( H%xArea(SUL) > 0.0_dp .and. XMMS > 0.0_dp ) THEN
       valTmp = ( FOUR_RGASLATM_T * aerVol * HSTAR_EPOX * kPart ) &
              / ( H%xArea(SUL) * xmms                          )
    ENDIF
    !
    val3 = 0.0_dp
    IF ( valTmp > 0.0_dp ) val3 = 1.0_dp / valtmp
    !
    ! Account for small reaction rates:
    gamma = 0.0_dp
    IF ( kPart >= 1.e-8_dp ) gamma = 1.0_dp / ( val1 + val2 + val3 )
    IF ( gamma <  0.0_dp   ) gamma = 0.0_dp
  END FUNCTION EpoxUptkGamma

  FUNCTION IEPOXuptk1stOrd( srMw, doScale, H ) RESULT( k )
    !
    ! Sets the heterogenous chemistry rate for first-order
    ! uptake of ICHE, IEPOXA, IEPOXB, and IEPOXD.
    !
    REAL(dp),       INTENT(IN) :: srMw           ! sqrt( mol wt )
    LOGICAL,        INTENT(IN) :: doScale        ! =T for HMML, else F
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
    REAL(dp)                   :: gamma          ! local vars
    !
    k     = 0.0_dp
    gamma = 0.0_dp
    !
    ! Only consider inorganic aqueous aerosols with RH > 35%.
    IF ( RELHUM >= CRITRH ) THEN
       !
       ! Get GAMMA for IEPOX hydrolysis
       gamma = EpoxUptkGamma( srMw, H )
       !
       ! Scale down gamma if [H+] > 8d-5 (cf Riedel et al, 2015)
       IF ( doScale .and. ( H%H_PLUS > 8.0e-5_dp ) ) THEN
          gamma = gamma / 30.0_dp
       ENDIF
       !
       ! Uptake by tropospheric sulfate
       k = k + Ars_L1k( H%xArea(SUL), H%xRadi(SUL), gamma, srMw )
    ENDIF
  END FUNCTION IEPOXuptk1stOrd

  FUNCTION MGLYuptk1stOrd( srMw, H ) RESULT( k )
    !
    ! Computes the reaction rate [1/s] for 1st order uptake of MGLY and PYAC.
    !
    REAL(dp),       INTENT(IN) :: srMw           ! sqrt( mol wt )
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: gamma, k       ! rxn prob [1], rxn rate [1/s]
    !
    k     = 0.0_dp
    gamma = 0.0_dp
    !
    ! Only consider inorganic aqueous aerosols with RH > 35%.
    IF ( RELHUM >= CRITRH ) THEN
       !
       ! Define gamma for MGLY: Obtained by scaling gamma GLYX by the
       ! ratio of effective Henry's law constants for GLYX (3d7) and
       ! MGLY (3.7d3) (eam, 02/2015):
       gamma = 3.6e-7_dp
       !
       ! Uptake by tropospheric sulfate
       k = k + Ars_L1k( H%xArea(SUL), H%xRadi(SUL), gamma, srMw )
    ENDIF
  END FUNCTION MGLYuptk1stOrd

  FUNCTION VOCuptk1stOrd( srMw, gamma, H ) RESULT( k )
    !
    ! Computes the rxn rate [1/s]for 1st-order uptake of several VOC species.
    !
    REAL(dp),       INTENT(IN) :: srMw, gamma    ! sqrt( mol wt ), rxn prob
    TYPE(HetState), INTENT(IN) :: H              ! Hetchem State
    REAL(dp)                   :: k              ! rxn rate [1/s]
    !
    ! Initialize
    k  = 0.0_dp
    !
    ! Only consider inorganic aqueous aerosols with RH > 35%.
    IF ( RELHUM >= CRITRH ) THEN
       k = k + Ars_L1k( H%xArea(SUL), H%xRadi(SUL), gamma, srMw )
       k = k + Ars_L1k( H%xArea(BKC), H%xRadi(BKC), gamma, srMw )
       k = k + Ars_L1k( H%xArea(ORC), H%xRadi(ORC), gamma, srMw )
       k = k + Ars_L1k( H%xArea(SSA), H%xRadi(SSA), gamma, srMw )
       k = k + Ars_L1k( H%xArea(SSC), H%xRadi(SSC), gamma, srMw )
       k = k + Ars_L1k( H%xArea(SLA), H%xRadi(SLA), gamma, srMw )
       k = k + Ars_L1k( H%xArea(IIC), H%xRadi(IIC), gamma, srMw )
    ENDIF
  END FUNCTION VOCuptk1stOrd

END MODULE fullchem_RateLawFuncs
!EOC
