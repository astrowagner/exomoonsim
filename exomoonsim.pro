function exomoonsim,moon_mass=moon_mass,moon_inc=moon_inc,moon_ecc=moon_ecc,moon_a=moon_a,trials=trials,dir=dir,verbose=verbose,doplot=doplot,pause=pause,precision=precision

starttime=systime(/JULIAN)

if not keyword_set(dir) then dir='/Users/kevinwagner/Desktop/ExoMoonSim/single-run/'

if not keyword_set(trials) then trials=1 ; number of trials to average over

sigss=[] & perrss=[] & amperrss=[]

for trialnum=0,trials-1 do begin

;initialize system 

system_distance=1.3 ;system distance in parsecs
star_temp = 6500.;5700.;
star_radius = 1.0 ;stellar radius in solar radii
star_mass = 1.0 ;stellar mass in solar masses

planet_a = 1.8 ;planet orbital semi-major axis, in au
planet_albedo = 0.3;
planet_radius = 1.0;3.0 ; Jupiter radii
planet_mass = 0.3 ;planet mass in Jupiter masses
planet_inc = 45.
planet_ecc = 0.3;
planet_omega=150.0
planet_bigOmega=150.0
planet_t0=3.

if not keyword_set(moon_a) then moon_a = 18.;30. ; moon orbital semi-major axis, in Jupiter radii
moon_albedo = 0.3;
moon_radius = 1.0 ; moon radius in Earth radii

if not keyword_set(moon_mass) then moon_mass = 1.; moon mass in Earth masses
if not keyword_set(moon_inc) then moon_inc = 50.

if not keyword_set(moon_ecc) then moon_ecc = 0.05;
moon_omega=0.0
moon_bigOmega=0.0
moon_t0 = 0.0
retrograde=0

ref_t0=2000. ;reference epoch


telescope_diameter =3.0;meter
wavelength = 0.5 ;micron
contlimit=1e-9 ;contrast limit (5 snr in 1 hr, used to calculate astrometric precision if not forced)

force_precision=1
	if not keyword_set(precision) then astrometric_precision=0.0001 $ ; arcsec
		else astrometric_precision=precision
	;resthresh=0.01; ;astrometric residual for "good" orbit fit to planet astrometry
	res_std=1000.0 ;after 2nd trial. number of standard deviations away that is considered the threshhold

start = 2025.25
duration = 5.0*365.25 ;days
texp = 1. ;hours
spacing = 0.;random overhead 23.0

binwidth=0.1;1 ;days to bin over in end
	if keyword_set(doplot) then binwidth=0.5
pstart=4. ;start period to test
pend=30.
testwidth=0.01 ;period test step width (days)

;constants
au2m  =149597870700.
rsun2m=695700000.
rjup2m=71492000.
rear2m=6378000.

msun2kg=1.988*(10.0^30.0)
mjup2kg=1.898*(10.0^27.0)
mear2kg=5.972*(10.0^24.0)

if not keyword_set(verbose) then verbose=0
if not keyword_set (doplot) then doplot=0

if verbose then print
if verbose then print, '----------[ Beginning ExoMoon Simulator ]----------'

;----------------[ Calculate basic details ]--------------------------

;Planet-moon center of mass in au
cm_au=(moon_mass*mear2kg)/(planet_mass * mjup2kg + moon_mass*mear2kg) * (moon_a*rjup2m/au2m)
;moon-planet center of mass in au
moon_cm_au=(planet_mass*mjup2kg)/(planet_mass * mjup2kg + moon_mass*mear2kg) * (moon_a*rjup2m/au2m)

if verbose then print
if verbose then print, 'System properties:'
if verbose then print, 'System distance (pc) = ',system_distance
if verbose then print
if verbose then print, 'Stellar properties:'
if verbose then print, 'Stellar Mass (Msun) = ',star_mass
if verbose then print, 'Stellar Radius (Rsun) = ',star_radius
if verbose then print, 'Stellar Temperature (K) = ',star_temp
if verbose then print
if verbose then print, 'Planet properties:'
if verbose then print, 'Planet semi-major axis (au) = ',planet_a
if verbose then print, 'Planet inclination (deg) = ',planet_inc
if verbose then print, 'Planet eccentricity = ',planet_ecc
if verbose then print, 'Planet omega = ',planet_omega
if verbose then print, 'Planet Omega = ',planet_bigOmega

if verbose then print, 'Planet albedo =',planet_albedo
if verbose then print, 'Planet radius (RJup) = ',planet_radius 
if verbose then print, 'Planet mass (MJup) = ',planet_mass 
if verbose then print
if verbose then print, 'Moon properties:'
if verbose then print, 'Moon semi-major axis (Rpl) = ',moon_a
if verbose then print, 'Moon albedo = ',moon_albedo
if verbose then print, 'Moon radius (Rearth) = ',moon_radius
if verbose then print, 'Moon mass (MEarth) = ',moon_mass; moon mass in Earth masses
if verbose then print
if verbose then print, 'Planet-moon center of mass in au from planet= ',cm_au
if verbose then print, 'Planet-moon center of mass in mas from planet= ',cm_au/system_distance*1000.
if verbose then print, 'Planet-moon astrometric signal full amplitude in mas = ',2.0*cm_au/system_distance*1000.
input_amp=cm_au/system_distance*1000.

if verbose then print
planet_period=((planet_a)^(3.0/2.0)) / sqrt(star_mass+(planet_mass*mjup2kg/msun2kg)+(moon_mass*mear2kg/msun2kg))
if verbose then print, 'Planet+moon orbital period around star (yr) =',planet_period
moon_period=( ( moon_a *  1.0 / (au2m/rjup2m) )^(3.0/2.0))/sqrt( (planet_mass*mjup2kg + moon_mass*mear2kg)/msun2kg)  * 365.25
if verbose then print, 'Planet - Moon orbital period about COM (days) = ',moon_period
if trialnum eq 0 then print, 'Planet - Moon orbital period (Siderial, days) = ',moon_period
if verbose then print
if verbose then print, 'Observation Properties:'
if verbose then print, 'Telescope Diameter (m)',telescope_diameter
if verbose then print, 'Central Wavelength (micron) = ',wavelength ;micron
if verbose then print, 'Campaign Duration (days) = ',duration ;days
if verbose then print, 'Observation Exposure Time (hours) =', texp ;hours
if verbose then print

amp=2.0*cm_au/system_distance*1000.
if verbose then print, 'Telescope FWHM  in mas = ',(wavelength*1e-6)/(telescope_diameter)*206265.*1000.
fwhm=(wavelength*1e-6)/(telescope_diameter)*206265.*1000.
;if verbose then print, 'SNR required for 2 sigma detection ',2.0*fwhm/amp


if 1 then begin


csec=(!PI*(planet_radius*rjup2m)^2.0)/(4.0*!PI*(planet_a*au2m)^2.0)
if verbose then print, 'Starlight intercepted by planet (max contrast) = ',csec
if verbose then print, 'Planet albedo = ',planet_albedo
if verbose then print, 'Planet contrast = ',planet_albedo*csec
planetcont=planet_albedo*csec
snr=5.0*planet_albedo*csec/contlimit

snr=snr*sqrt(texp)

if verbose then print, 'Planet SNR (1 hrs, 5sig=1e-8 cont) = ',snr
if verbose then print, 'Astrometric precision on planet (mas) = ',fwhm/snr

if not force_precision then astrometric_precision=0.001*fwhm/snr

;print
csec=(!PI*(moon_radius*rear2m)^2.0)/(4.0*!PI*(planet_a*au2m)^2.0)
if verbose then print, 'Starlight intercepted by moon (max contrast) = ',csec
if verbose then print, 'Moon albedo = ',moon_albedo
if verbose then print, 'Moon contrast = ',moon_albedo*csec
if verbose then print, 'Moon - planet flux ratio = ',planet_albedo*csec/planetcont
;print
if keyword_set(pause) then hak
endif

;----------------[ Plot things ]--------------------------



fit_success=0
resav=99999
orbfitnum=0
;resarr=[]

;first search for file, if exists load resarr, if does not exist set blank
resfile=file_search(dir,'resarr.sav')
;print, 'resfile = ',resfile
;print, 'resfile len =',strlen(resfile)
if verbose then begin
if strlen(resfile) gt 0 then print,'Residual file found... loading.' $
	else print, 'Residual file not found... Creating.'
endif
if strlen(resfile) gt 0 then restore,resfile $
	else resarr=[]


;

;res_std=3.0 ;after 2nd trial. number of standard deviations away that is considered the threshhold
resthresh=0.1 ;just to start out
while resav gt resthresh do begin
while fit_success eq 0 do begin
orbfitnum=orbfitnum+1
if verbose then print, 'Planet orbit fit attempt = ',orbfitnum
if verbose then print
if verbose then print, 'Simulating observation...'
;hak
if verbose then print




nobs = duration*24.0/(texp+spacing)

if verbose then print, 'Observation duration (days) = ', duration
if verbose then print, ' Observation Spacing = ',spacing
if verbose then print, 'Exposure time of single observation (hrs) = ',texp
if verbose then print, 'Number of observations = ',nobs

if verbose then print
if verbose then print, ''

start_phase=0. ;deg E of N



;planet_angles=[]
;moon_angles=[]
com_x=[]
com_y=[]
planet_x=[]
planet_y=[]
planet_orbit_com_x=[]
planet_orbit_com_y=[]
moon_orbit_com_x=[]
moon_orbit_com_y=[]
times=[]
for obs=0,nobs-1 do begin


	if verbose then print
	if verbose then print, 'Beginning Observation #',obs
	if verbose then print, 'Time since start (hr) = ',obs*(texp+spacing)
	if verbose then print, 'Time since start (days) = ',obs*(texp+spacing)/24.0
	if verbose then print, 'Time since start (yr) = ',obs*(texp+spacing)/24.0/365.25


	if verbose then print, 'Planet orbital period complete = ',(obs*(texp+spacing)/24.0/365.25) / (planet_period)
	if verbose then print, 'Moon orbital period complete = ',(obs*(texp+spacing)/24.0) / (moon_period)
	
	time=obs*(texp+spacing)/24.0/365.25
	

	pos=binary_star_orbit(planet_a,planet_ecc,planet_period,planet_inc,planet_omega,planet_bigomega,planet_t0,ref_t0,time)
	com_x=[com_x,pos[0]]
	com_y=[com_y,pos[1]]
	if verbose then print,'Planet-moon COM x,y position = ',pos[0:1]
	
	
	ppos=binary_star_orbit(cm_au,moon_ecc,moon_period/365.25,moon_inc,moon_omega,moon_bigomega,moon_t0,ref_t0,time)
	if retrograde then ppos[0]=-ppos[0]
	planet_x=[planet_x,pos[0]+ppos[0]]
	planet_y=[planet_y,pos[1]+ppos[1]]
	planet_orbit_com_x=[planet_orbit_com_x,ppos[0]]
	planet_orbit_com_y=[planet_orbit_com_y,ppos[1]]
	
	pppos=binary_star_orbit(moon_cm_au,moon_ecc,moon_period/365.25,moon_inc,moon_omega,moon_bigomega,moon_t0,ref_t0,time)
	if retrograde then pppos[0]=-pppos[0]
	
	moon_orbit_com_x=[moon_orbit_com_x,pppos[0]]
	moon_orbit_com_y=[moon_orbit_com_y,pppos[1]]
	
	
	if verbose then print,'Planet x,y position from COM = ',ppos[0:1]
	if verbose then print,'Planet x,y position = ',pos[0:1]+ppos[0:1]
	
	;hak

	times=[times,start+time]


;hak
endfor

errx=randomn(Seed,nobs*2) * astrometric_precision; ; arcsec
erry=errx[nobs:2.0*nobs-1]
errx=errx[0:nobs-1]

d=system_distance
planet_true_x=(planet_x)/d ;+ errx
planet_true_y=(planet_y)/d ;+ erry
planet_obs_x=(planet_x)/d + errx
planet_obs_y=(planet_y)/d + erry
planet_orbit_com_x=planet_orbit_com_x/d
planet_orbit_com_y=planet_orbit_com_y/d
moon_orbit_com_x=moon_orbit_com_x/d
moon_orbit_com_y=moon_orbit_com_y/d
planet_obs_r=sqrt(planet_obs_x*planet_obs_x+planet_obs_y*planet_obs_y)
planet_true_r=sqrt(planet_true_x*planet_true_x+planet_true_y*planet_true_y)

planet_obs_theta=atan(planet_obs_y,planet_obs_x)/!DTOR mod 360.
planet_true_theta=atan(planet_true_y,planet_true_x)/!DTOR mod 360.

planet_obs_theta[where(planet_obs_theta lt 0)]=planet_obs_theta[where(planet_obs_theta lt 0)]+360.
planet_true_theta[where(planet_true_theta lt 0)]=planet_true_theta[where(planet_true_theta lt 0)]+360.

com_r=sqrt(com_x*com_x+com_y*com_y)



;---------- cut out dates


;cutinds=[3000:4000] ; quick test
timesmod= times mod 1.0
cutinds=where(timesmod gt 0.83)

nobs=nobs-n_elements(cutinds)
remove,cutinds,planet_x,planet_y,planet_true_x,planet_true_y,planet_obs_x,planet_obs_y,planet_obs_r,planet_true_r,$
	planet_obs_theta,planet_true_theta,com_r,planet_orbit_com_y,planet_orbit_com_x,moon_orbit_com_x,moon_orbit_com_y,times


if verbose then print, 'Fitting orbit...'


;hak
for ii = 0,n_elements(times)-1 do if verbose then print, 'Time, R,theta =',times[ii],planet_obs_r[ii],planet_obs_theta[ii]

rands=randomn(Seed,6)
randstr=0.05
dr=planet_obs_r & dr[*]=astrometric_precision
dtheta=planet_obs_theta & dtheta[*]=0.1
pg=planet_period * (1.0 - rands[0]*randstr)
eg=planet_ecc * (1.0 - rands[1]*randstr)
ig=planet_inc * (1.0 - rands[2]*randstr)
og=planet_omega * (1.0 - rands[3]*randstr)
bog=planet_bigomega * (1.0 - rands[4]*randstr)
ag=planet_a * (1.0 - rands[5]*randstr)
fit=newt_raph_func(times,planet_obs_r,dr,planet_obs_theta,dtheta,pg,eg,ag,ig,og,bog,verbose=verbose)

if finite(fit[0]) eq 0 then begin

	if verbose then print, 'Orbit fit failed to converge in max iterations.'
	if verbose then print, 'Rerunning with different guesses...'
;	print, 'Warning! Orbit fit failed!
	;print, 'Rerunning with different guesses...'

	;return,[!values.f_nan,!values.f_nan]

endif else fit_success=1

endwhile ; fit_success while

if verbose then print
if verbose then print
if verbose then print, 'Orbit fit complete.'
if verbose then print
if verbose then print,'Retrieved planet_period = ',fit[0]
if verbose then print,'Retrieved planet_t0 = ',fit[1]
if verbose then print, 'Retrieved planet_ecc = ',fit[2]
if verbose then print, 'Retrieved planet_a = ',fit[3]*system_distance
if verbose then print, 'Retrieved planet_inc = ',fit[4]
if verbose then print, 'Retrieved planet_omega = ',fit[5]
if verbose then print, 'Retrieved planet_bigOmega = ',fit[6]

if verbose then print

if verbose then print,'Actual planet_period = ',planet_period
if verbose then print,'Actual planet_t0 = ',planet_t0
if verbose then print, 'Actual planet_ecc = ',planet_ecc
if verbose then print, 'Actual planet_a = ',planet_a
if verbose then print, 'Actual planet_inc = ',planet_inc
if verbose then print, 'Actual planet_omega = ',planet_omega
if verbose then print, 'Actual planet_bigOmega = ',planet_bigomega
if verbose then print
if verbose then print,'Error planet_period = ',fit[0]-planet_period
if verbose then print,'Error planet_t0 = ',fit[1]-planet_t0
if verbose then print, 'Error planet_ecc = ',fit[2]-planet_ecc
if verbose then print, 'Error planet_a = ',fit[3]*system_distance-planet_a
if verbose then print, 'Error planet_inc = ',fit[4]-planet_inc
if verbose then print, 'Error planet_omega = ',fit[5]-planet_omega
if verbose then print, 'Error planet_bigOmega = ',fit[6]-planet_bigomega



;now recalculate orbit prediction


;planet_angles=[]
;moon_angles=[]
pred_x=[]
pred_y=[]
for obs=0,nobs-1 do begin

	;time=obs*(texp+spacing)/24.0/365.25
	time=times[obs]

	pos=binary_star_orbit(fit[3]*system_distance,fit[2],fit[0],fit[4],fit[5],fit[6],fit[1],ref_t0,time)
	pred_x=[pred_x,pos[0]]
	pred_y=[pred_y,pos[1]]
	;if verbose then print,'Planet-moon COM x,y position = ',pos[0:1]
	
	
	;hak
	;times=[times,start+time]

;hak
endfor



pred_r=sqrt(pred_x*pred_x+pred_y*pred_y)


;calculate offset here
;shift by obs number, subtract, keep best residuals
reses=[]
sfs=[]
maxs=planet_period*365.25*24.0/(texp+spacing)

for sf=0,min([n_elements(pred_r)-1,fix(maxs)]) do begin
if verbose then print, 'Testing offset = ', sf
pred_rs=pred_r[sf:n_elements(pred_r)-1]
res=total((pred_rs/d-planet_obs_r)^2.0)
reses=[reses,res]
sfs=[sfs,sf]
endfor
if verbose then print,n_elements(reses)
el=min(where(reses eq min(reses)))
if verbose then print, 'Offset (obs) = ',el
if verbose then print, 'Offset (yr) = ',el*(texp+spacing)/24.0 / 365.25

;print, 'Orbit fit residual / sqrt(nobs)= ', sqrt(min(reses)/n_elements(reses))
;resthresh=100. ; if above this number, repeat
resav=sqrt(min(reses)/n_elements(reses))

;if more than 10 elements just use the last 10 for similarity in moon mass
if n_elements(resarr) gt 10 then begin

	rresarr=reverse(resarr)
	rresarr=rresarr[0:10]

endif else rresarr=resarr

if n_elements(rresarr) gt 1 then resthresh=mean(rresarr)+res_std*stddev(rresarr)
if verbose then print, 'Orbit fit residual / sqrt(nobs)= ', resav
if verbose then print, 'Orbit fit residual / sqrt(nobs) threshold = ',resthresh
if resav gt resthresh then begin
	;if verbose then print, 'Bad orbit fit! Repeating process.'
	print, 'Bad orbit fit! Repeating process.'
	print, 'Orbit fit residual / sqrt(nobs)= ', resav
	print, 'Orbit fit residual / sqrt(nobs) threshold = ',resthresh
	fit_success=0
	;	hak
endif else begin
 if verbose then print, 'Planet Orbit fit residuals less than threshhold. Proceeding. '
 resarr=[resarr,resav]
 save,filename=dir+'resarr.sav',resarr
endelse

endwhile ;resav while


offset=el*(texp+spacing)/24.0 / 365.25


;planet_angles=[]
;moon_angles=[]
pred_x=[]
pred_y=[]
for obs=0,nobs-1 do begin

	;time=obs*(texp+spacing)/24.0/365.25
	time=times[obs]

	pos=binary_star_orbit(fit[3]*system_distance,fit[2],fit[0],fit[4],fit[5],fit[6],fit[1],ref_t0,time+offset)
	pred_x=[pred_x,pos[0]]
	pred_y=[pred_y,pos[1]]
	;if verbose then print,'Planet-moon COM x,y position = ',pos[0:1]
	
	
	;hak
	;times=[times,start+time]

;hak
endfor

planet_fit_period=fit[0]


pred_r=sqrt(pred_x*pred_x+pred_y*pred_y)


pred_theta=atan(pred_y,pred_x)/!DTOR mod 360.

pred_theta[where(pred_theta lt 0)]=pred_theta[where(pred_theta lt 0)]+360.






;----------plotting -----------------------------


if doplot then begin

cgps_open,dir+'exomoonsim.pdf',xsize=10,ysize=7
!p.multi=[0,2,2]
;cgplot,charsize=1,planet_angles

;cgplot,charsize=1,moon_angles

;cgplot,charsize=1,com_x,com_y
plotsym,0,0.2,/fill

zoomn=fix(planet_period*365.25*24.0/(texp+spacing))


cgplot,psym=8,title='T(pl) ='+sigfig(planet_period,3)+' yr, T(mn) ='+sigfig(moon_period,3)+' d, q= '+sigfig(moon_mass/planet_mass * mear2kg/mjup2kg,3),charsize=1,(planet_x)/d,(planet_y)/d,xrange=[-2,1.5],yrange=[-2,2.1],xtitle='X (arcsec)',ytitle='Y (arcsec)'
cgoplot,planet_obs_x,planet_obs_y,color='red',psym=8
cgoplot,(planet_x)/d,(planet_y)/d,psym=8
cgoplot,com_x/d,com_y/d,linestyle=1;,color='green'
cgoplot,pred_x/d,pred_y/d,color='blue',thick=4,psym=8
cgoplot,[-100,100],[0,0],linestyle=1
cgoplot,[0,0],[-100,100],linestyle=1
cgtext,-1.8,1.8,'Mstar='+sigfig(star_mass,3)+' Msun, Mpl='+sigfig(planet_mass,3)+' MJup, d='+sigfig(system_distance,3)+' pc',charsize=1
x=-1.55
y=-1.4
cgoplot,planet_orbit_com_x[0:500]*10.0+x,planet_orbit_com_y[0:500]*10.0+y
cgoplot,[x,x],[y-0.25,y-0.05];-0.75,-0.55]
cgtext,x-0.35,y-0.4,'Planet Orbit CoM x 10',charsize=1
cgtext,x-0.35,y+0.25,'Moon Orbit CoM x 10',charsize=1
cgoplot,moon_orbit_com_x[0:500]*10.0+x,moon_orbit_com_y[0:500]*10.0+y


plotsym,3,2,/fill
cgoplot,0,0,psym=8
plotsym,3,1.5,/fill
cgoplot,0,0,psym=8,color='yellow'

plotsym,0,0.5,/fill
;npd=30
npd=25;fix(moon_period*24.0/(texp+spacing)/4.0)
zoomn=npd
;xrange=[min(planet_x[0:npd]/d),max(planet_x[0:npd]/d)],yrange=[min(planet_y[0:npd]/d),max(planet_y[0:npd]/d)]
w=max(planet_x[0:npd]/d)-min(planet_x[0:npd]/d)
w=0.0
wx=max(planet_y[0:npd]/d-w/2.0)-min(planet_y[0:npd]/d) - (max(planet_x[0:npd]/d-w/2.0)-min(planet_x[0:npd]/d))
cgplot,title=strcompress('First '+string(npd)+' observations'),charsize=1,(planet_x[0:npd])/d,(planet_y[0:npd])/d,xtitle='X (arcsec)',xrange=[min(planet_x[0:npd]/d)-wx/2.0,max(planet_x[0:npd]/d)+wx/2.0],yrange=[min(planet_y[0:npd]/d-w/2.0),max(planet_y[0:npd]/d)+w/2.0]
;,ytitle='Y (arcsec)',xrange=[min(planet_x[0:npd]/d),max(planet_x[0:npd]/d)],yrange=[min(planet_y[0:npd]/d),max(planet_y[0:npd]/d)]
cgoplot,pred_x[0:npd]/d,pred_y[0:npd]/d,color='blue',thick=4,psym=8
cgoplot,planet_obs_x[0:npd],planet_obs_y[0:npd],color='red',psym=8
cgoplot,(planet_x[0:npd])/d,(planet_y[0:npd])/d
cgoplot,com_x[0:npd]/d,com_y[0:npd]/d,linestyle=1,color='black',thick=8

x=min(pred_x[0:npd]/d)
y=min(pred_y[0:npd]/d)


;x=0.57
;y=-0.82

x=x;+0.01;8
y=y+0.015

if 1 then begin
plotsym,0,0.5,/fill
cgoplot,x,y,psym=8
;plotsym,0,0.1,/fill
;cgoplot,x,y,psym=8,color='gray'
endif



cgoplot,planet_orbit_com_x[0:500]+x,planet_orbit_com_y[0:500]+y
cgoplot,moon_orbit_com_x[0:500]+x,moon_orbit_com_y[0:500]+y


;cgoplot,[x,x],[y-0.005,y-0.002]
;cgtext,x-0.01,y-0.007,'Planet orbit CoM',charsize=1



x=max(pred_x[0:npd]/d)+0.005
y=max(pred_y[0:npd]/d)+0.002

cgoplot,[x-0.02,x-0.017]+0.009,[y-0.001,y-0.001]-0.0015-0.007
cgoplot,[x-0.02,x-0.017]+0.009,[y-0.005,y-0.005]-0.0015-0.008,linestyle=1,color='black',thick=4
cgoplot,[x-0.0185,x-0.0185]+0.009,[y-0.009,y-0.009]-0.0015-0.009,psym=8,color='red'
cgoplot,[x-0.0185,x-0.0185]+0.009,[y-0.013,y-0.013]-0.0015-0.011,psym=8,color='blue'


cgtext,x-0.015+0.009,y-0.001-0.01,'Planet',charsize=1
cgtext,x-0.015+0.009,y-0.005-0.011,'CoM',charsize=1
cgtext,x-0.015+0.009,y-0.009-0.012,'Obs.',charsize=1
cgtext,x-0.015+0.009,y-0.013-0.013,'Orb. Fit',charsize=1




cgplot,title='e(pl,mn)='+sigfig(planet_ecc,2)+' , '+sigfig(moon_ecc,2)+', i(pl,mn)='+sigfig(planet_inc,3)+' , '+sigfig(moon_inc,3),charsize=1,times,planet_obs_r,yrange=[min(planet_obs_r),max(planet_obs_r)],color='red',psym=8,xtitle='Time',ytitle='Observed Separation (arcsec)'
cgoplot,times,planet_true_r,psym=8,thick=5
cgoplot,times,pred_r/d,color='blue',thick=5,psym=8





if 1 then begin
cgplot,charsize=1,planet_obs_r,color='red',yrange=[min(planet_obs_r[0:zoomn-1]),max(planet_obs_r[0:zoomn-1])],psym=8,xrange=[0,zoomn-1],xtitle='Observation Number',ytitle='Observed Separation (arcsec)'
cgoplot,planet_true_r,thick=5
cgoplot,pred_r/d,color='blue',thick=4,psym=8
;if verbose then print, com_x/d
;if verbose then print,com_r/d
;hak
cgoplot,com_r/d,thick=8,linestyle=1;,color='green'
endif


zoomn=fix(90.*24.0/(texp+spacing))

endif ;doplot

rres=planet_obs_r-pred_r/d


srres=smooth(rres,10.,/edge_zero)

if doplot then begin

plotsym,0,0.6,/fill


cgplot,charsize=1,times,planet_obs_r-pred_r/d,color='red',psym=8,xtitle='Time',ytitle='Separation Residual (arcsec)',title='Best-fit  Planet Orbit Subtracted (Full Duration)'
plotsym,0,0.3,/fill

cgoplot,times,srres;,psym=8

plotsym,0,0.6,/fill

;zoom
cgplot,charsize=1,times,planet_obs_r-pred_r/d,color='red',psym=8,xrange=[times[0],times[zoomn-1]],xtitle='Time',ytitle='Separation Residual (arcsec)',title='Best-fit  Planet Orbit Subtracted (90 days)'
plotsym,0,0.3,/fill

cgoplot,times,srres;,psym=8




;adj=min(rres)
;rres=rres-adj

;cgplot,charsize=1,rres,color='red',psym=8,xrange=[0,zoomn-1],xtitle='Observation Number',ytitle='Adj. Separation Residual (arcsec)'


;
; CALLING SEQUENCE:
;             epfold,time,rate,raterr=raterr,pstart=pstart,pstop=pstop, 
;                    nbins=nbins,sampling=sampling,/chisq
;                       
; 
; INPUTS:
;             time : a vector containing the time in arbitary units 
;                    (usually to be assumed seconds)
;             rate : a vector containing the countrate; if not given,
;                    the times are assumed to come from individual events
;             pstart:   lowest period to be considered
;             pstop:    highest period to be considered
;
if verbose then print, n_elements(rres)

if verbose then print, 'Finding periods and phase folding...'
;pstart=10.*24.*3600.
;pstop=100.*24.*3600.
;period=epfold(times*365.25,srres,pstart=pstart,pstop=pstop,/chatty,/mjd)

;if verbose then print, 'Returned Period = ',period/(24.*3600.)
;if verbose then print, 'Period / texp = ',period/(24.*3600.)/texp
;pday=period/(24.*3600.)
;if verbose then print, 'Folding...'
if 0 then begin
A=[]
fit=sinefit(times-start,rres,A)
; y = A[0] * sin(A[1]*x + A[2]) + A[3]
cgoplot,A[0] * sin(A[1] * (times-start) + A[2])+A[3],color='blue',thick=10



if verbose then print, 'Frequency (1/yr) = ',A[1] ; 1/yr
if verbose then print, 'Period (yr) = ',2.0*!PI/A[1]
if verbose then print, 'Period (day) = ',2.0*!PI/A[1] * 365.25

if verbose then print, 'Actual Period (day) ', moon_period
if verbose then print, 'Period Error (day) = ',abs(moon_period-2.0*!PI/A[1] * 365.25)
if verbose then print

pday=2.0*!PI/A[1] * 365.25
period=pday*24.*3600.
endif

endif ;doplot if

;now loop
;pday=moon_period ;force to correct value
chisqs=[]
pps=[]
sigs=[]
;test n * 0.1 days to either side


if verbose then print, 'Testing period range = ',pstart,pend
for pp=pstart,pend,testwidth do begin

if verbose then print, 'Testing moon period (days) = ',pp

pday=pp
period=pday*24.*3600.
;if verbose then print, (times-start)*365.25 mod (period/(24.*3600.))


;bin

nbin=fix( (period/(24.*3600.) )) / binwidth

if verbose then print, 'Bin width (days) = ',binwidth
if verbose then print, 'Number of bins = ',nbin

phase=(times-start)*365.25 mod (period/(24.*3600.))
amp=[]
t=[]
n=[]
s=[]

for ii = 0 , nbin-1 do begin

	values=rres[where(phase ge ii*binwidth and phase lt ii*binwidth+1)]
	med=mean(values)
	amp=[amp,med]
	t=[t,ii*binwidth+binwidth/2.0]
	n=[n,n_elements(values)]
	s=[s,stddev(values)]

endfor

err=s/sqrt(n)


;cgplot,charsize=1,(times-start)*365.25 mod (period/(24.*3600.)),rres,psym=8,xrange=[0,fix(pday)],color='gray',xtitle='Phase-folded day',ytitle='Separation Residual (arcsec)',yrange=[-max(abs(rres)),max(abs(rres))],title='Moon period = '+sigfig(pday,3)+' days'
;plotsym,0,1,/fill
;cgoplot,t,amp,psym=8,color='red',err_yhigh=[s/sqrt(n)],err_ylow=[s/sqrt(n)],err_thick=4
;cgoplot,[0,max(t)],[0,0],linestyle=2,thick=8


;now fit sine to t, amp
A=[]
fit=sinefitfp(t,amp,A,pday)
; y = A[0] * sin(A[1]*x + A[2]) + A[3]
;cgoplot,t,A[0] * sin(A[1] * t + A[2])+A[3],color='blue',thick=10
sinemodel=A[0] * sin(A[1] * t + A[2])+A[3]
;now check chi-sq from line, and from sine



;repeat, for final residuals

;cgplot,charsize=1,(times-start)*365.25 mod (period/(24.*3600.)),rres-sinemodel,psym=8,xrange=[0,fix(pday)],color='gray',xtitle='Phase-folded day',ytitle='Separation Residual (arcsec)'
;cgplot,charsize=1,t,amp-sinemodel,psym=8,color='red',err_yhigh=[s/sqrt(n)],err_ylow=[s/sqrt(n)],err_thick=4,xtitle='Phase-folded day',ytitle='Separation Residual (arcsec)',yrange=[-max(abs(rres)),max(abs(rres))],title='Moon period = '+sigfig(pday,3)+' days'
;cgoplot,[0,max(t)],[0,0],linestyle=2,thick=8



chisqzero=0
chisqwave=0
for ii = 0, nbin-1 do begin
	chisq=(amp[ii]*amp[ii])/(err[ii]*err[ii])/(nbin)
	chisqzero=chisqzero+chisq ;from line
	
	chisq=((amp[ii]-sinemodel[ii])^2.0) / (err[ii]*err[ii]) / (nbin-4)
	chisqwave=chisqwave+chisq

endfor
if verbose then print
if verbose then print, 'Chi-sq before sine model subtraction = ',chisqzero
if verbose then print, 'Chi-sq final = ',chisqwave
if verbose then print, 'Ratio = ',chisqzero/chisqwave
if verbose then print, 'Difference = ',chisqzero-chisqwave
;sig=
if verbose then print

;cgtext,10,max(amp),'Chi-sq = '+sigfig(chisqwave,3)
sigs=[sigs,chisqzero-chisqwave]
chisqs=[chisqs,chisqwave]
pps=[pps,pp]

endfor ;pp for

;el=min(where(chisqs eq min(chisqs)))

el=max(where(sigs eq max(sigs)))


if verbose then print
if verbose then print
if verbose then print, '-----------------[ Final Results : ]------------------'

if verbose then print, 'Tested synodic period range = ',pstart,pend


if verbose then print,' Maximum chi sq ratio = ',sigs[el]

if verbose then print,' chi sq = ',chisqs[el]
if verbose then print, ' For period (days, synodic) = ',pps[el]
if verbose then print
if verbose then print, ' Actual period (days, sidereal) = ',moon_period
if retrograde then sign=-1.0 else sign=1.0
siderealperiod=1.0/((1/pps[el])+(sign*1.0/(365.25*planet_fit_period)))

if verbose then print, ' Retrieved period (days, sidereal) = ',siderealperiod
if verbose then print, ' Error (%) = ',abs(siderealperiod-moon_period)/moon_period * 100.0
if verbose then print

perr=abs(siderealperiod-moon_period)/moon_period * 100.0
;now repeat for best


if verbose then print, 'Retesting moon period (days) = ',pps[el]

pday=pps[el]
period=pday*24.*3600.
;if verbose then print, (times-start)*365.25 mod (period/(24.*3600.))

;keep these the same
;bin
;binwidth=2.

nbin=fix( (period/(24.*3600.) )) / binwidth

if verbose then print, 'Bin width (days) = ',binwidth
if verbose then print, 'Number of bins = ',nbin

phase=(times-start)*365.25 mod (period/(24.*3600.))
amp=[]
t=[]
n=[]
s=[]

for ii = 0 , nbin-1 do begin

	values=rres[where(phase ge ii*binwidth and phase lt ii*binwidth+1)]
	med=mean(values)
	amp=[amp,med]
	t=[t,ii*binwidth+binwidth/2.0]
	n=[n,n_elements(values)]
	s=[s,stddev(values)]

endfor

err=s/sqrt(n)

if doplot then begin

plotsym,0,0.3,/fill

cgplot,charsize=1,(times-start)*365.25 mod (period/(24.*3600.)),rres,psym=8,xrange=[0,fix(pday)],color='gray',xtitle='Phase-folded day',ytitle='Separation Residual (arcsec)',yrange=[-max(abs(rres)),max(abs(rres))],title='Moon synodic period = '+sigfig(pday,3)+' days'
plotsym,0,0.75,/fill
cgoplot,t,amp,psym=8,color='red',err_yhigh=[s/sqrt(n)],err_ylow=[s/sqrt(n)],err_thick=4
cgoplot,[0,max(t)],[0,0],linestyle=2,thick=8

endif
;now fit sine to t, amp
A=[]
fit=sinefitfp(t,amp,A,pday)


; y = A[0] * sin(A[1]*x + A[2]) + A[3]
if doplot then cgoplot,t,A[0] * sin(A[1] * t + A[2])+A[3],color='blue',thick=6;10
sinemodel=A[0] * sin(A[1] * t + A[2])+A[3]
;now check chi-sq from line, and from sine
if doplot then cgtext,'Sidereal Period = '+sigfig(siderealperiod,3)+' days, Input Period = '+sigfig(moon_period,3),charsize=1,0.2,max(abs(rres))*0.8
if doplot then cgtext,textoidl('M_{Planet} = '+sigfig(planet_mass,2)+' M_{Jup}, M_{Moon} = '+sigfig(moon_mass,2)+' M_{Earth}'),charsize=1,0.2,min(rres)*0.95


retrieved_amp=A[0]*1000.
retrieved_amp=retrieved_amp*d
amperr=abs(retrieved_amp-input_amp)/input_amp*100.

if doplot then begin
cgtext,'Semi-amp. (SA) = '+sigfig(retrieved_amp/d,2)+' mas, Input SA = '+sigfig(input_amp/d,2),charsize=1,0.2,max(abs(rres))*0.65


;repeat, for final residuals

;cgplot,charsize=1,(times-start)*365.25 mod (period/(24.*3600.)),rres-sinemodel,psym=8,xrange=[0,fix(pday)],color='gray',xtitle='Phase-folded day',ytitle='Separation Residual (arcsec)'
cgplot,charsize=1,t,amp-sinemodel,psym=8,color='red',err_yhigh=[s/sqrt(n)],err_ylow=[s/sqrt(n)],err_thick=4,xtitle='Phase-folded day',ytitle='Separation Residual (arcsec)',yrange=[-max(abs(rres)),max(abs(rres))],title='Moon synodic period = '+sigfig(pday,3)+' days'
cgoplot,[0,max(t)],[0,0],linestyle=2,thick=8
endif


chisqzero=0
chisqwave=0
for ii = 0, nbin-1 do begin
	chisq=(amp[ii]*amp[ii])/err[ii]/err[ii]/nbin
	chisqzero=chisqzero+chisq ;from line
	
	chisq=((amp[ii]-sinemodel[ii])^2.0)/ err[ii]/err[ii]/(nbin-4)
	chisqwave=chisqwave+chisq

endfor
if verbose then print
if verbose then print, 'Chi-sq before sine model subtraction = ',chisqzero
if verbose then print, 'Chi-sq final = ',chisqwave
if verbose then print, 'Ratio = ',chisqwave/chisqzero
if verbose then print

if doplot then begin
xd=1
sc=0.35
cgtext,xd,sc*75.0*stddev(amp-sinemodel),'Planet SNR = '+sigfig(snr,3),charsize=1
cgtext,xd,sc*60.0*stddev(amp-sinemodel),'Astrometric Precision (mas) = '+sigfig(1000*astrometric_precision,3),charsize=1
cgtext,xd,sc*45.0*stddev(amp-sinemodel),'Amplitude Error (%) = '+sigfig(amperr,3),charsize=1
cgtext,xd,sc*30.0*stddev(amp-sinemodel),'Period Error (%) = '+sigfig(perr,3),charsize=1


if verbose then print, 'Input amp = ',input_amp
if verbose then print, 'Retrieved amp = ',retrieved_amp
;hak
cgtext,xd,-30.0*sc*stddev(amp-sinemodel),'Sine Chi-sq = '+sigfig(chisqwave,3),charsize=1
cgtext,xd,-45.0*sc*stddev(amp-sinemodel),'Flat Chi-sq = '+sigfig(chisqzero,3),charsize=1
cgtext,xd,-60.0*sc*stddev(amp-sinemodel),'Ratio = '+sigfig(chisqzero/chisqwave,3),charsize=1
cgtext,xd,-75.0*sc*stddev(amp-sinemodel),'Cadence (hr) = '+sigfig(texp+spacing,3),charsize=1

ppsids=1.0/((1/pps)+(sign*1.0/(365.25*planet_fit_period)))


cgplot,ppsids,sigs,xtitle='Tested Sidereal Period (day)',ytitle=textoidl('\chi^2_{\nu, flat} - \chi^2_{\nu,sine}'),color='dodger blue',charsize=1,xrange=[min(ppsids),max(ppsids)]
cgoplot,[moon_period,moon_period],[-99999,99999],linestyle=1,thick=8
cgoplot,ppsids,sigs,color='dodger blue'
endif



sig=(chisqzero-chisqwave)







if doplot then cgps_close,/pdf



;hak



if verbose then print
if verbose then print, 'Number of observations = ',nobs
if verbose then print, 'Cumulative Exposure Time (hrs) = ',texp*nobs
if verbose then print, 'Cumulative Exposure Time (days) = ',texp*nobs/24.

if verbose then print, 'Clock time (hrs) = ',(texp+spacing)*nobs
if verbose then print, 'Clock time (days) = ',(texp+spacing)*nobs/24.

if verbose then print

sigss=[sigss,sig]
perrss=[perrss,perr]
amperrss=[amperrss,amperr]

		print, 'Trial, Chisq Diff, p err %, amp err % = ',trialnum,sig,perr,amperr


endfor ; trial for

sig=mean(sigss)
perr=mean(perrss)
amperr=mean(amperrss)


if verbose then print, 'Completed simulation in ',(systime(/JULIAN)-starttime)*86400./60.,' minutes.'
if verbose then print, '= ',(systime(/JULIAN)-starttime)*86400./3060.,' Hours.'



if verbose then print, ' Significance, Period error (%) = 




return,[sig,perr,amperr]




end