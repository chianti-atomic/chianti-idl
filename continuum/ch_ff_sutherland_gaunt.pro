
function ch_ff_sutherland_gaunt, iz, temp, wvl, kev=kev

;+
; NAME:
;    CF_FF_SUTHERLAND_GAUNT
;
; PURPOSE:
;    Returns the temperature-averaged Gaunt factor calculated from the
;    coefficients provided by Sutherland (1998, 300, 321).
;
; CATEGORY:
;    CHIANTI; continuum.
;
; CALLING SEQUENCE:
;     Result = CH_FF_SUTHERLAND_GAUNT( Z, temp, wvl )
;
; INPUTS:
;    IZ      Integer giving the charge on the ion for which the gaunt
;            factor is needed. Must take a value from 1 to 30.
;    TEMP    Temperature (in K). Can be a scalar or vector.
;    WVL     Wavelengths in angstroms. Can be a scalar or vector. 
;
; KEYWORD PARAMETERS:
;    KEV:     If set, then WVL is assumed to contain energies in keV units
;             rather than wavelengths in Angstroms.
;
; OUTPUTS:
;    The temperature-averaged free-free Gaunt factor. It will be a 2D
;    array of size NWVL x NT, where NT is the size of TEMP, and NWVL
;    is the size of WVL. If the supplied temperatures and/or wavelengths
;    are outside the range of validity of the Sutherland fitting formula, then
;    the gaunt factor is set to zero at these values.
;
; MODIFICATION HISTORY:
;    Ver.1, 18-Nov-2026, Peter Young
;      Extracted from the code of sutherland.pro.
;-

kb=1.38062d-16   ; erg/K
h=6.6262d-27     ; erg s
c=2.997925d+10   ; cm/s
ryd=2.17992d-11  ; erg
factor=5.44436d-39  ; this is f_k of Eq.15 of Sutherland

;
; Read free-free gaunt factors
;
read_gffgu,g2,u,gff

;
; * keV units *
;
IF keyword_set(kev) THEN BEGIN
  wvl_save=wvl
  wvl=12.398/wvl   ; convert energies to angstroms
  wvl=reverse(wvl)
ENDIF 

nwvl=n_elements(wvl)
nt=n_elements(temp)

;
; The code below is necessary because the subscripts input to bilinear
; must be two-dimensional.
;
IF nt EQ 1 THEN BEGIN
  t=double([temp,temp])
  nt=2
  swtch_t=1b
ENDIF ELSE BEGIN
  t=double(temp)
  swtch_t=0b
ENDELSE
;
IF nwvl EQ 1 THEN BEGIN
  w=double([wvl,wvl])
  nwvl=2
  swtch_w=1b
ENDIF ELSE BEGIN
  w=double(wvl)
  swtch_w=0b
ENDELSE 

ident_t = make_array(max([nt,2]),val=1.,/double)
ident_wvl = make_array(nwvl,val=1.,/double)

;
; Compute the array U from the WVL and TEMP inputs. Use it to construct
; the 2D index array I_UU that will be input to bilinear.
;
uu = h*c*1.d8/kb*(1/w)#(1/t)
i_uu = (ALOG10(uu)+4.d)*10.d

;
; Compute the gamma^2 array (GG) from TEMP. Use it to construct the 2D
; index array I_GG that will be input to bilinear.
;
gg = float(iz)^2*ryd/kb* ident_wvl #(1/t)
i_gg = (ALOG10(gg)+4.d)*5.d

;
; Use interpolation to obtain the Gaunt factors from GFF using the
; indices I_GG and I_UU.
; If the specified indices are outside the bounds of the data, then
; set log_gff to -100.
;
missing=-100.
log_gff_interp = bilinear(alog10(gff),i_gg,i_uu,missing=missing)

;
; Reformat the array in the case of NT=1 and/or NWVL=1.
;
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

return,gff_interp

END
