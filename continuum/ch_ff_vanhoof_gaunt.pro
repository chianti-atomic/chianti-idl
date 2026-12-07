
FUNCTION ch_ff_vanhoof_gaunt, charge, temp, wvl, kev=kev

;+
; NAME:
;     CH_FF_VANHOOF_GAUNT
;
; PURPOSE:
;     Compute the temperature-averaged free-free Gaunt factor using data
;     from van Hoof et al. (2015, MNRAS, 449, 11).
;
; CATEGORY:
;     CHIANTI; continuum.
;
; CALLING SEQUENCE:
;     Result = CH_FF_VANHOOF_GAUNT( Z, Temp, Wvl )
;
; INPUTS:
;    CHARGE  Integer giving the charge on the ion. Must take a
;            value from 1 to 30.
;    TEMP    Temperature (in K). Can be a scalar or vector.
;    WVL     Wavelengths in angstroms. Can be a scalar or vector. 
;
; KEYWORD PARAMETERS:
;    KEV:     If set, then WVL is assumed to contain energies in keV units
;             rather than wavelengths in Angstroms.
;
; OUTPUTS:
;    The temperature-averaged free-free Gaunt factor. It will be a 2D
;    array of size NT x NWVL, where NT is the size of TEMP, and NWVL
;    is the size of WVL. If the supplied temperatures and/or wavelengths
;    are outside the range of validity of the Hoof fitting formula, then
;    the gaunt factor is set to zero at these values.
;
; EXAMPLE:
;    Compute Gaunt factor for an ion of charge +4:
;
;    IDL> logt=findgen(21)/10.+6.0
;    IDL> wvl=findgen(100)+1.
;    IDL> gff=ch_ff_vanhoof_gaunt(4,10.^logt,wvl)
;
; MODIFICATION HISTORY:
;    Ver.1, 21-Oct-2026, Peter Young
;-


IF n_params() LT 3 THEN BEGIN
  print,'Use:  IDL> result=ch_ff_vanhoof_gaunt( charge, temp, wvl [, /kev] )'
  return,-1
ENDIF 

IF typename(charge) NE 'INT' AND typename(charge) NE 'LONG' THEN BEGIN
  message,/info,/cont,'The input CHARGE must be an integer. Returning...'
  return,-1
ENDIF 

IF charge LT 1 OR charge GT 30 THEN BEGIN
  message,/info,/cont,'The input CHARGE must be between 1 and 30. Returning...'
  return,-1
ENDIF 

datadir=concat_dir(!xuvtop,'continuum')
datafile='gauntff_merged_Z'+strpad(trim(charge),2,fill='0')+'.dat'
datafile=concat_dir(datadir,datafile)

result=query_ascii(datafile,info)
nlines=info.lines

all_file=strarr(nlines)

openr,lin,datafile,/get_lun
readf,lin,all_file
free_lun,lin

chck=strpos(all_file,'number of grid points in gam2 and u direction')
k=where(chck GE 0)
nlines=0 & ncols=0
reads,all_file[k[0]],format='(2i5)',ncols,nlines

chck=strpos(all_file,'start value for log(gam2)')
k=where(chck GE 0)
reads,all_file[k[0]],format='(f9.0)',log_gam2_start

chck=strpos(all_file,'start value for log(u)')
k=where(chck GE 0)
reads,all_file[k[0]],format='(f9.0)',log_u_start

chck=strpos(all_file,'stepsize in dex for log(gam2) and log(u)')
k=where(chck GE 0)
reads,all_file[k[0]],format='(f9.0)',stepsize

;
; Define log(gamma^2) and log(u) arrays
;
log_gam2=findgen(ncols)*stepsize+log_gam2_start
log_u=findgen(nlines)*stepsize+log_u_start

;
; Read the Gaunt factor array (gff).
;  - gff[*,0] corresponds to gff as a function of gamma2 (fixed u)
;  - gff[0,*] corresponds to gff as a function of u (fixed gamma2)
;
data_string=all_file[-nlines:-1]
gff=dblarr(ncols,nlines)
format='('+trim(ncols)+'e16.0)'
reads,data_string,gff,format=format

;-----
temp=double(temp)
wvl=double(wvl)

;
; If /keV specified, then the input WVL needs to be converted to Angstroms
; in order to calculate the free-free continuum. At the end of the routine
; WVL gets converted back to keV using WVL_SAVE.
;
IF keyword_set(kev) THEN BEGIN
  wvl_save=wvl
  efact=12.398/wvl^2   ; hc/E^2 factor to multiply continuum by (remember
                       ; wvl is energies in keV at this stage)
  wvl=12.398/wvl   ; convert energies to angstroms
ENDIF ELSE BEGIN
  efact=1d0
ENDELSE

nt=n_elements(temp)
nw=n_elements(wvl)

;
; The code below is necessary because the subscripts input to bilinear
; must be two-dimensional.
;
IF nt EQ 1 THEN BEGIN
  t=[temp,temp]
  nt=2
  swtch_t=1b
ENDIF ELSE BEGIN
  t=temp
  swtch_t=0b
ENDELSE
;
IF nw EQ 1 THEN BEGIN
  w=[wvl,wvl]
  nw=2
  swtch_w=1b
ENDIF ELSE BEGIN
  w=wvl
  swtch_w=0b
ENDELSE 

cc=2.997825d18    ; speed of light (Ang/s)
hkt=4.1356692d-15 / 8.61735d-5 / t   ; h/kT
ryd=2.17992d-11  ; erg
kb=1.38062d-16   ; erg/K

ident_w = make_array(nw,val=1.,/double)
ident_t = make_array(nt,val=1.,/double)

;
; Create a 2D array index (i_uu) for log(u).
; 
hkt=hkt # ident_w
uu=hkt * (ident_t # (cc/w))
i_uu=(alog10(uu)-log_u_start)/stepsize

;
; Create a 2D array index (i_gg) for log(gam2).
; 
gg = float(charge)^2*ryd/kb*( 1./t # ident_w )
i_gg=(alog10(gg)-log_gam2_start)/stepsize

;
; If the specified indices are outside the bounds of the data, then set log_gff to -100.
;
missing=-100.
log_gff_interp=bilinear(alog10(gff),i_gg,i_uu,missing=missing)

;
; Swap wavelength and temperature dimensions to be consistent with
; other freefree routines.
;
log_gff_interp=transpose(temporary(log_gff_interp))

CASE 1 OF
  swtch_t AND swtch_w: log_gff_interp=log_gff_interp[[0],0]
  swtch_t AND ~swtch_w: log_gff_interp=log_gff_interp[0,*]
  ~swtch_t AND swtch_w: log_gff_interp=log_gff_interp[*,0]
  ELSE:
ENDCASE

gff_interp=10.^log_gff_interp
k=where(log_gff_interp EQ missing,nk)
IF nk NE 0 THEN gff_interp[k]=0.

;
; Convert angstroms back to keV.
;
IF keyword_set(kev) THEN wvl=temporary(wvl_save)

;
; Swap wavelength and temperature dimensions to be consistent with
; other freefree routines.
;
return,gff_interp

END
