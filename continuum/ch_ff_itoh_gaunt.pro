
function ch_ff_itoh_gaunt, iz, temp, wvl, kev=kev

;+
; NAME:
;    CF_FF_ITOH_GAUNT
;
; PURPOSE:
;    Returns the temperature-averaged Gaunt factor calculated from the
;    coefficients provided by Itoh et al. (ApJS 128, 125, 2000).
;
; CATEGORY:
;    CHIANTI; continuum
;
; CALLING SEQUENCE:
;     Result = CH_FF_ITOH_GAUNT( Z, temp, wvl )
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
;    are outside the range of validity of the Itoh fitting formula, then
;    the gaunt factor is set to zero at these values.
;
; MODIFICATION HISTORY:
;    Ver.1, 21-Oct-2026, Peter Young
;      Extracted from the code for itoh.pro.
;-


IF n_params() LT 3 THEN BEGIN
  print,'Use:  IDL> result = ch_ff_itoh_gaunt( iz, temp, wvl, kev=kev)'
  return,-1
ENDIF

temp=double(temp)
wvl=double(wvl)

;
; If /keV specified, then the input WVL needs to be converted to Angstroms
; in order to calculate the free-free continuum. At the end of the routine
; WVL gets converted back to keV using WVL_SAVE.
;
IF keyword_set(kev) THEN BEGIN
  wvl_save=wvl
  wvl=12.398/wvl   ; convert energies to angstroms
ENDIF

nt=n_elements(temp)
nw=n_elements(wvl)

cc=2.997925d+18   ; ang/s
hk=4.135667696d-15 / 8.617333262d-5
hkt=hk/ temp

;
; chk is used to flag locations where the temperature and wavelength 
; are outside of the range of validity of the Itoh fitting formula
;
chk=bytarr(n_elements(temp),nw)

t=(alog10(temp)-7.25)/1.25d0 # (dblarr(nw) +1.)
ind=where( (t LT -1.0) OR (t GT 1.0) )
IF ind[0] NE -1 THEN chk[ind]=1

little_u=hkt # (cc/wvl)
u=(alog10(little_u)+1.5)/2.5d0    ; this is the big-U of Itoh et al.
ind=where( (u LT -1.0) OR (u GT 1.0) )
IF ind[0] NE -1 THEN chk[ind]=1

hkt=hkt # (dblarr(nw) +1.)

openr,lun,!xuvtop+'/continuum/itoh.dat',/get_lun
data=dblarr(121,30)    ; 30 is the number of elements (H to Zn)
readf,lun,data
free_lun,lun

int=dblarr(nt,nw)

IF typename(iz) NE 'INT' AND typename(iz) NE 'LONG' THEN BEGIN
  message,/info,/cont,'The input IZ must be an integer. Returning...'
  return,-1
ENDIF 

IF iz LT 1 OR iz GT 30 THEN BEGIN
  message,/info,/cont,'The input IZ must be between 1 and 30. Returning...'
  return,-1
ENDIF 

a=data[*,iz-1]
a=[0d0,a]
gf= A(1) +A(2)*U +A(3)*U^2 +A(4)*U^3 +A(5)*U^4  $
       +A(6)*U^5+A(7)*U^6 +A(8)*U^7 +A(9)*U^8   $
       +A(10)*U^9 +A(11)*U^10   $
       +( A(12)+A(13)*U+A(14)*U^2+A(15)*U^3+A(16)*U^4  $
          +A(17)*U^5+A(18)*U^6+A(19)*U^7 +A(20)*U^8   $
          +A(21)*U^9 +A(22)*U^10 )*T  $
       +( A(23)+A(24)*U+A(25)*U^2+A(26)*U^3+A(27)*U^4   $
          +A(28)*U^5+A(29)*U^6+A(30)*U^7 +A(31)*U^8   $
          +A(32)*U^9 +A(33)*U^10 )*T^2  $
       +( A(34)+A(35)*U+A(36)*U^2+A(37)*U^3+A(38)*U^4  $
          +A(39)*U^5+A(40)*U^6+A(41)*U^7 +A(42)*U^8   $
          +A(43)*U^9 +A(44)*U^10 )*T^3  $
       +( A(45)+A(46)*U+A(47)*U^2+A(48)*U^3+A(49)*U^4  $
          +A(50)*U^5+A(51)*U^6+A(52)*U^7 +A(53)*U^8   $
          +A(54)*U^9 +A(55)*U^10 )*T^4  $
       +( A(56)+A(57)*U+A(58)*U^2+A(59)*U^3+A(60)*U^4  $
          +A(61)*U^5+A(62)*U^6+A(63)*U^7 +A(64)*U^8   $
          +A(65)*U^9 +A(66)*U^10 )*T^5  $
       +( A(67)+A(68)*U+A(69)*U^2+A(70)*U^3+A(71)*U^4  $
          +A(72)*U^5+A(73)*U^6+A(74)*U^7 +A(75)*U^8   $
          +A(76)*U^9 +A(77)*U^10 )*T^6  $
       +( A(78)+A(79)*U+A(80)*U^2+A(81)*U^3+A(82)*U^4  $
          +A(83)*U^5+A(84)*U^6+A(85)*U^7 +A(86)*U^8   $
          +A(87)*U^9 +A(88)*U^10 )*T^7  $
       +( A(89)+A(90)*U+A(91)*U^2+A(92)*U^3+A(93)*U^4  $
          +A(94)*U^5+A(95)*U^6+A(96)*U^7 +A(97)*U^8   $
          +A(98)*U^9 +A(99)*U^10 )*T^8  $
       +( A(100)+A(101)*U+A(102)*U^2+A(103)*U^3+A(104)*U^4  $
          +A(105)*U^5+A(106)*U^6+A(107)*U^7+A(108)*U^8  $
          +A(109)*U^9+A(110)*U^10)*T^9  $
       +( A(111)+A(112)*U+A(113)*U^2+A(114)*U^3+A(115)*U^4  $
          +A(116)*U^5+A(117)*U^6+A(118)*U^7+A(119)*U^8  $
          +A(120)*U^9+A(121)*U^10)*T^10

ind=where(chk NE 0)
IF ind[0] NE -1 THEN gf[ind]=0d0

;
; Swap wavelength and temperature dimensions to be consistent with
; other freefree routines.
;
gf=transpose(gf)

;
; Convert wvl back to keV.
;
IF keyword_set(kev) THEN wvl=temporary(wvl_save)

return,gf

END
