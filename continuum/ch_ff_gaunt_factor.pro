
FUNCTION ch_ff_gaunt_factor, charge, temp, wvl, kev=kev, $
                             sutherland=sutherland, itoh=itoh, $
                             vanhoof=vanhoof

;+
; NAME:
;    CF_FF_GAUNT_FACTOR
;
; PURPOSE:
;    Returns the temperature-averaged Gaunt factor that is used to
;    derive the CHIANTI free-free continuum.
;
; CATEGORY:
;    CHIANTI; continuum.
;
; CALLING SEQUENCE:
;     Result = CH_FF_GAUNT_FACTOR( Charge, temp, wvl )
;
; INPUTS:
;    Charge  Integer giving the charge on the ion for which the gaunt
;            factor is needed. Must take a value from 1 to 30.
;    TEMP    Temperature (in K). Can be a scalar or vector.
;    WVL     Wavelengths in angstroms. Can be a scalar or vector. 
;
; KEYWORD PARAMETERS:
;    KEV:     If set, then WVL is assumed to contain energies in keV units
;             rather than wavelengths in Angstroms.
;    ITOH:    If set, the Itoh (2000) Gaunt factors are used.
;    SUTHERLAND: If set, the Sutherland (1998) Gaunt factors are used.
;    VANHOOF  If set, the Van Hoof et al. (2015) Gaunt factors are used.
;
; OUTPUTS:
;    The temperature-averaged free-free Gaunt factor. It will be a 2D
;    array of size NWVL x NT, where NT is the size of TEMP, and NWVL
;    is the size of WVL.
;
; CALLS:
;    CH_FF_SUTHERLAND_GAUNT, CH_FF_ITOH_GAUNT, CH_FF_VANHOOF_GAUNT.
;
; PROGRAMMING NOTES:
;    CHIANTI has Gaunt factor data from multiple sources. This routine
;    sets the default calculation to be used for the database. Keywords
;    are available to select other options.
;
; MODIFICATION HISTORY:
;    Ver.1, 03-Dec-2026, Peter Young
;-


CASE 1 OF 
  keyword_set(sutherland): gaunt_factor=ch_ff_sutherland_gaunt(charge, temp, wvl, kev=kev)
  keyword_set(itoh): gaunt_factor=ch_ff_itoh_gaunt(charge, temp, wvl, kev=kev)
  keyword_set(vanhoof): gaunt_factor=ch_ff_vanhoof_gaunt(charge, temp, wvl, kev=kev)
  ELSE: BEGIN
    ;
    ; Default
    ; -------
    ; This uses the Sutherland data for the parameter ranges where Itoh is
    ; not valid. This has been the default up to CHIANTI 11.
    ;
    gaunt_factor=ch_ff_itoh_gaunt(charge, temp, wvl, kev=kev)
    k=where(gaunt_factor EQ 0.,nk)
    IF nk GT 0 THEN BEGIN
      gaunt_factor2=ch_ff_sutherland_gaunt(charge, temp, wvl, kev=kev)
      gaunt_factor[k]=gaunt_factor2[k]
    ENDIF 
  ENDELSE 
ENDCASE 

return,gaunt_factor

END
