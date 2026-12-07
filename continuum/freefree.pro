
PRO freefree, temp, wvl, int, sumt=sumt, dem_int=dem_int, $
                      photons=photons, min_abund=min_abund, verbose=verbose, $
                      kev=kev, em_int=em_int, sngl_ion=sngl_ion, element=element, $
                      abund_file=abund_file, ioneq_file=ioneq_file, $
                      itoh=itoh,sutherland=sutherland,vanhoof=vanhoof

;+
; NAME:
;     FREEFREE
;
; PURPOSE:
;     Computes the free-free (bremsstrahlung) continuum spectrum for
;     an ionized plasma.
;
; CATEGORY:
;     CHIANTI; continuum.
;
; CALLING SEQUENCE:
;     FREEFREE, Temp, Wvl, Int
;
; INPUTS:
;     Temp:   Temperature (in K). Can be an array. If the input
;             DEM_INT= is used then the temperatures must be spaced at
;             equal intervals of 
;             log10(T). E.g., log T=6.0, 6.1, 6.2, 6.3, ...
;
;     Wvl:    Wavelengths in angstroms. Can be a scalar or vector. If /keV is
;             set, then WVL is assumed to contain energies in keV units.
;
; OPTIONAL INPUTS:
;     Dem_Int:  This should be the same size as TEMP and contain
;               differential emission measure values. Specifying
;               DEM_INT places a restriction on TEMP (see above). Note
;               that DEM_INT values are multiplied by the factor dT
;               within the routine, whereas EM_INT values are not.
;
;     Em_Int:   This should be the same size as TEMP and contain
;               emission measure values. Note
;               that DEM_INT values are multiplied by the factor dT
;               within the routine, whereas EM_INT values are not. If
;               neither EM_INT or DEM_INT are specified, then a EM_INT
;               vector of same size as TEMP with values of unity is
;               assumed.
;
;     Min_Abund:This keyword allows the specification of a minimum abundance, 
;               such that any elements with an abundance (relative to 
;               hydrogen) less than MIN_ABUND will not be included in the 
;               calculation. E.g., MIN_ABUND=1e-5.
;
;     Abund_File: The name of an element abundance file to use. If not
;                 specified, then a widget will appear allowing you to
;                 choose one of CHIANTI abundance files.
;
;     Ioneq_File: The name of an ionization equilibrium file to use. If
;                 not specified, then the default CHIANTI ionization
;                 file (!ioneq_file) is used.
;
;     Sngl_Ion: A string containing the name of an ion in CHIANTI
;               format (e.g., 'fe_21' for Fe XXI). Can be an array. The
;               continuum will only be calculated for the specified
;               ions. 
;
;     Element:  Either the atomic number of an element, or the
;               symbol name (e.g., 'Fe' for iron). If set, then the
;               continuum will only be computed for the specified
;               element. This can not be an array.
;	
; KEYWORD PARAMETERS:
;     SUMT:    The default is to output the intensity array as an array 
;              of size (nwvl x nT). Setting this keyword performs a sum 
;              over the temperatures to yield a vector of same size as 
;              the input wavelengths, thus producing the complete 
;              free-free spectrum.
;
;     PHOTONS: Gives output emissivity in photon units rather than ergs.
;
;     KEV:     If set, then WVL is assumed to contain energies in keV units
;              rather than wavelengths in Angstroms.
;
;     VERBOSE: If set, then information will be printed to the screen.
;
;     ITOH:    If set, then the Itoh (2000) Gaunt factors are used.
;
;     SUTHERLAND:  If set, then the Sutherland (1998) Gaunt factors are
;                  used.
;
;     VANHOOF: If set, then the Van Hoof et al. (2015) Gaunt factors are
;              used.
;
; OUTPUTS:
;     Int:    Free-free continuum intensity in units of 
;             10^-40 erg cm^3/s/sr/Angstrom  
;             [ integral(N_H N_e dh) in cm^-5 ] if a DEM is not defined. 
;
;             If DEM values are defined, it is assumed that they are given
;             as N_H N_e dh/dT.  The units are 10^-40 erg/cm^2/s/sr/Angstrom. 
;
;             If T is given as a 1-D array, then the output will be a 2-D array,
;             with one element for each temperature and wavelength 
;             (but also see SUMT).
;
;             If the keyword /keV is set, then the units of INT will be 
;             10^-40 erg cm^3/s/sr/keV
;
; CALLS:
;     CH_FF_GAUNT_FACTOR, READ_ABUND, CH_CHOOSE_ABUND, READ_IONEQ, GET_IEQ
;
; PROGRAMMING NOTES:
;     The routine CH_FF_GAUNT_FACTOR determines the default source of the
;     free-free Gaunt factors. The user can control which calculation is
;     used using keyword parameters (see above).
;
;     To calculate the continuum spectrum the user should specify
;     whether the plasma structure is specified through a differential
;     emission measure (DEM) curve or through emission measure (EM)
;     values. For the former, the DEM values are specified through the
;     DEM_INT keyword and for the latter the EM values are specified
;     through the EM_INT keyword. If neither are specified EM_INT
;     values of unity are assumed.
;
;     If DEM_INT values are specifed they must be specified on a
;     temperature scale that has constant intervals in log10(T). EM_INT
;     values do not have this restriction.
;
;     Note that EM_INT must be used for isothermal plasmas.
;
; EXAMPLE:
;     IDL> abfile=ch_choose_abund()
;     IDL> wvl=findgen(100)+1.
;     IDL> freefree,1e7,wvl,int,abund_file=abfile
;     IDL> freefree,1e7,wvl,int,abund_file=abfile,element='fe'
;
; MODIFICATION HISTORY:
;    Ver.1, 5-Dec-2001, Peter Young
;         Completely revised to call the separate itoh.pro and 
;         sutherland.pro routines.
;
;    V. 2, 21-May-2002,  Giulio Del Zanna (GDZ),
;          Corrected the description of the  units.
;          Added verbose keyword and a printout.
;
;    V. 3, 22-May-2002,  Peter Young (PRY)
;          Added MIN_ABUND optional input.
;          Changed ioneq_t to ioneq_logt (GDZ).
;
;    V 4, 25-May-2005, GDZ 
;                  corrected routine header.
;
;    V. 5, 9-Mar-2006, Peter Young
;          Added /kev keyword
;
;    V. 6, 9-May-2008, Peter Young & Kevin Tritz
;          Modifed code so that temperatures can be specified in a unordered
;          list.
;
;    V. 7, 7-Oct-2009, Peter Young
;          Added EM_INT= keyword; simplified how the routine decides
;          which calculation to use (Itoh or Sutherland)
;
;    v. 8, 8-Jun-2010, Ken Dere
;           added print statement following check for params
;
;    v. 9, 5-Sep-2012, Peter Young
;           updated header (no change to code).
;
;    v.10, 26-Apr-2019, Peter Young
;          Removed common block; added ABUND_FILE, IONEQ_FILE, ELEMENT
;          and SNGL_ION inputs.
;
;    v.11, 19-Aug-2019, Peter Young
;          Updated header; deleted some old, commented-out code;
;          removed references to no_setup.
;
;    v.12, 07-Dec-2026, Peter Young
;          Major overhaul of routine, which now calls ch_ff_gaunt_factor to
;          get the Gaunt factor; numerical constants have been updated to
;          modern values.
;-

IF n_params() lt 3 then begin
  print,'Use: IDL> freefree, temp, wvl, int [, /sumt, dem_int=, em_int= '
  print,'                    /photons, min_abund=, /verbose, /kev, '
  print,'                    sngl_ion=, element=, ioneq_file='
  print,'                    abund_file=, /itoh, /sutherland, /vanhoof ] '
  print,'  '
  return
ENDIF 

kb=1.380649d-16   ; erg/K
h=6.62607015d-27     ; erg s
c=2.997925d+10   ; cm/s
factor=5.44436d-39  ; this is f_k of Eq.15 of Sutherland
rescale=1.d+40

;
; Use a widget to select the abundance file if not specified by abund_file.
;
IF n_elements(abund_file) EQ 0 THEN BEGIN
  abund_file=ch_choose_abund()
ENDIF
read_abund,abund_file,abund,ab_ref, element=element

;
; Always use the default ioneq file, unless specified by user.
;
IF n_elements(ioneq_file) EQ 0 THEN ioneq_file=!ioneq_file
read_ioneq,ioneq_file,ioneq_logt,ioneq, ioneq_ref, element=element, sngl_ion=sngl_ion

zmax=max(where(abund gt 0.))+1

IF n_elements(min_abund) EQ 0 THEN min_abund=0.
k=where(abund LT min_abund,nk)
IF nk NE 0 THEN abund[k]=0.

n_ioneq_logt=n_elements(ioneq_logt)

nwvl=n_elements(wvl)
nt=n_elements(temp)

t=double(temp)
w=double(wvl)

int=dblarr(nwvl,nt)

ident_t = make_array(nt,val=1.,/double)
ident_wvl = make_array(nwvl,val=1.,/double)

;
; * keV units *
;
IF keyword_set(kev) THEN BEGIN
  efact=12.398/w^2   ; hc/E^2 factor to multiply continuum by
  w=12.398/w   ; convert energies to angstroms
ENDIF ELSE BEGIN
  efact=1d0
ENDELSE

;
; Note that wvl has been converted to Angstroms at this stage, so no
; correction for the /kev keyword is required.
; 
IF keyword_set(photons) THEN BEGIN
  erg2phot=( w # (dblarr(nt) + 1.) ) / 1.9864d-8
ENDIF ELSE BEGIN
  erg2phot= (dblarr(nwvl) + 1. ) # (dblarr(nt) + 1.)
ENDELSE

;
; DEM_INT and EM_INT implementation
; ---------------------------------
;  If DEM_INT is specified then it's necessary to multiply by the
;  DEM values by the factor dT (=ln(10)*T*d(log10(T)).
;
;  I implement this by introducing a keyword dT. If dT=1 then a DEM is
;  assumed, while dt=0 implies EM values. In the latter case DEM_INT
;  is set to be EM_INT.
;
;  EM_VALS is set to be DEM_INT or EM_INT and is used in the rest of
;  the code.
;
CASE 1 OF 
  n_elements(dem_int) NE 0 AND n_elements(em_int) NE 0: BEGIN
    message,/info,/cont,'Please specify only one of DEM_INT and EM_INT. Returning...'
    return
  END
 ;
  n_elements(dem_int) EQ 0 AND n_elements(em_int) NE 0: BEGIN
    em_vals=em_int
    dt=0
  END 
 ;
  n_elements(dem_int) NE 0 AND n_elements(em_int) EQ 0: BEGIN
    em_vals=dem_int
    dt=1
  END 
 ;
  n_elements(dem_int) EQ 0 AND n_elements(em_int) EQ 0: BEGIN
    em_vals=dblarr(nt)+1.
    dt=0
  END 
ENDCASE

;
; Make sure EM_VALS has same size as TEMP
;
em_vals=double(em_vals)
IF n_elements(em_vals) NE n_elements(temp) THEN BEGIN
  message,/info,/cont,'Warning, number of elements of DEM_INT (EM_INT) must match the '+ $
          'number of temperatures. Returning...'
  return
ENDIF 

;
; Evaluate the quantity 'demfactor', this is simply the factor dT and
; so if /dt is not set then demfactor is set to 1.
;
IF keyword_set(dt) THEN BEGIN
  IF n_elements(temp) LT 2 THEN BEGIN
    message,/info,/cont,'Two or more temperatures must be specified if DEM_INT is specified. Returning...'
    return
  ENDIF 
 ;
  lt1=alog10(t[0:nt-2])
  lt2=alog10(t[1:*])
  mean_lt=mean(lt2-lt1)
  max_LT=max(lt2-lt1)
  min_LT=min(lt2-lt1)
  IF max_LT-mean_LT GE 0.05*mean_LT OR mean_LT-min_LT GE 0.05*mean_LT THEN BEGIN
    message,/info,/cont,'Error, LOG10 TEMP needs to be evenly spaced if DEM_INT is specified.'+ $
            'For example, LOG10 TEMP should be spaced at 0.1 dex intervals.'
    return
  ENDIF 
  demfactor=t*mean_lt/alog10(exp(1))
END ELSE BEGIN
  demfactor = make_array(nt,val=1.,/double) 
ENDELSE 

uu = h*c*1.d8/kb*(1./w)#(1./t)

FOR charge=1,30 DO BEGIN
  gaunt_factor=ch_ff_gaunt_factor(charge,temp,wvl,kev=kev, $
                                  sutherland=sutherland, itoh=itoh, $
                                  vanhoof=vanhoof)

  rad=gaunt_factor*exp(-uu)*charge^2*( (1/w^2) # (1./sqrt(t)) ) * $
      factor*c*1d8*rescale * erg2phot

  FOR elt=charge,30 DO BEGIN
    IF abund[elt-1] NE 0. THEN BEGIN 
      ion_frac=get_ieq(temp,elt,charge+1,ioneq_logt=ioneq_logt, $
                       ioneq_frac=ioneq)
     ;
      IF total(ion_frac) GT 0. THEN BEGIN 
        int=int+rad*abund[elt-1]* $
               (ident_wvl # (ion_frac*em_vals*demfactor) )
      ENDIF 
    ENDIF 
  ENDFOR
ENDFOR 

IF keyword_set(sumt) THEN int=total(int,2)

END

