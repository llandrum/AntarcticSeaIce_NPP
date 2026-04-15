; modified for use with limitation terms (light, nutrient)
; September 2025
;
; calculates and saves correlations and regressions between user-specified sea ice variable and NPP
; (also user-specified season, years) for the CESM2-LE.
; Assumes seasonal averages already exist.
;
; LLandrum
; July 2025
;----------------------------------------------------------------------------------
load "$NCARG_ROOT/lib/ncarg/nclscripts/csm/gsn_code.ncl"
load "$NCARG_ROOT/lib/ncarg/nclscripts/csm/gsn_csm.ncl"
load "$NCARG_ROOT/lib/ncarg/nclscripts/csm/contributed.ncl"
load "$NCARG_ROOT/lib/ncarg/nclscripts/csm/shea_util.ncl"
;load "/home/landrum/ncl/landrum_util.ncl"
load "/glade/u/home/landrum/ncl/landrum_util.ncl"

begin
; ==============================================================
; User defined parameters that specify region of globe to consider
; ==============================================================
   ice_var = "aice"
   ice_season = "OND"           ; 3-month season or "ANN"

   XLim = "Fe"
   XLimtype = "general"                 ; diat, sp or general (diat + sp)
   XLim_season = "OND"
   if (XLimtype.eq."general") then
      fvar_name = "diatC_spC_zint_150m_"+XLim+"_lim"
      var_name = "diatC_spC_zint_gen_"+XLim+"_lim"
   else
      fvar_name = XLimtype+"_"+XLim+"_lim_surf"
   end if

   corr_yr1 = 2000
   corr_yr2 = corr_yr1 + 9
   hem = "SH"

   CESM2_hist_case = "b.e21.BHISTcmip6.f09_g17.LE2-"
   CESM2_ssp_case =  "b.e21.BSSP370cmip6.f09_g17.LE2-"
   CESM2_case_short = "CESM2-LE"
   case_numbers2 = new(50,integer)
   case_numbers2(:9) = ispan(1001,1181,20)
   case_numbers2(10:19) = 1231
   case_numbers2(20:29) = 1251
   case_numbers2(30:39) = 1281
   case_numbers2(40:49) = 1301

   case_numbers = new(50,integer)
   case_numbers(:9) = ispan(1,10,1)
   case_numbers(10:19) = case_numbers(:9)
   case_numbers(20:29) = case_numbers(:9)
   case_numbers(30:39) = case_numbers(:9)
   case_numbers(40:49) = case_numbers(:9)

   scnumbers = sprinti("%0.3i",case_numbers)
   scnumbers2 = sprinti("%0.4i",case_numbers2)

   hist_case = CESM2_hist_case + scnumbers2+"."+scnumbers
   ssp_case = CESM2_ssp_case + scnumbers2+"."+scnumbers

   case1 = hist_case
   case2 = ssp_case

   ncases = dimsizes(case_numbers)

   case1_yr1 = 1850
   case1_yr2 = 2014

   case2_yr1 = 2015
   case2_yr2 = 2100

   data_dir = "your_input_directory/"
   ice_dir = data_dir+ice_var+"/monthly/"
   XLim_dir = data_dir+"/ocn/"+XLim+"_limit/monthly/"

   out_dir = "your_output_data_directory/"
 
   nyr_corr = corr_yr2 - corr_yr1 + 1

   month_names = (/"JAN","FEB","MAR","APR","MAY","JUN","JUL","AUG","SEP","OCT","NOV","DEC"/)
   if (typeof(ice_season).eq."integer") then
      season1_txt = month_names(ice_season)
   else
      season1_txt = ice_season
   end if
   if (typeof(XLim_season).eq."integer") then
      season2_txt = month_names(XLim_season)
   else     
      season2_txt = XLim_season
   end if

   if (corr_yr1.ne.corr_yr2) then
      fcorr = out_dir+"CESM2-LE."+ncases+"sim."+hem+"."+season1_txt+"_"+ice_var+"."+season2_txt+"_"+var_name+".corr."+corr_yr1+"-"+corr_yr2+".nc"
   else
      fcorr = out_dir+"CESM2-LE."+ncases+"sim."+hem+"."+season1_txt+"_"+ice_var+"."+season2_txt+"_"+var_name+".corr."+corr_yr1+".nc"
   end if

; ==============================================================
;-------------------------------------------------------------------------
; for now assuming years do not include both HIST and SSP
;-----------------------------------------------------------------------
  if (corr_yr2.le.case1_yr2) then
     case = case1
     case_yr1 = case1_yr1
     case_yr2 = case1_yr2
  else
     if (corr_yr1.ge.case2_yr1) then
        case = case2
        case_yr1 = case2_yr1
        case_yr2 = case2_yr2
     else
        print("Not coded for calculating for years spanning HIST and SSP")
        return
    end if
  end if

  fice = ice_dir+case+".cice.h."+ice_var+"."+season1_txt+"."+case_yr1+"01-"+case_yr2+"12.nc"
  fXLim = XLim_dir+case+".pop.h."+fvar_name+"."+season2_txt+"."+case_yr1+"01-"+case_yr2+"12.nc"

;-------------------------------------------------------------------------
; get variables then calculate correlations from ensemble means
;-----------------------------------------------------------------------
   ntot = nyr_corr*ncases

   f      = addfile (fice(0), "r")         ; get grid info and create variable arrays
   if (hem.eq."SH") then
      tmplat = f->TLAT
      shj = max(ind(tmplat(:,0).le.-40.))
      delete(tmplat)
   else
      print("not coded for NH yet")
      return
   end if
   TLAT = f->TLAT(:shj-1,:)
   TLON = f->TLON(:shj-1,:)
   ndim = dimsizes(TLAT)
   nj = ndim(0)
   ni = ndim(1)
   tmp = f->$ice_var$(0,0,0)                 ; for units

   var1 = new((/ntot,nj,ni/),float)
;   var1!0 = "case"
;   var1!1 = "year"
;   var1!2 = "nj"
;   var1!3 = "ni"

   var2  = var1

   dimNames = (/"nj","ni"/)
   dimSizes = (/nj,ni/)
   dimUnlim = (/False,False/)

   it1 = corr_yr1 - case_yr1
   it2 = it1 + nyr_corr - 1
   if (XLim_season.eq.ice_season) then
      it21 = it1
      it22 = it2
      lag_txt = ice_var+": "+var_name+" ("+corr_yr1+"-"+corr_yr2+")"
   else
      it21 = it1+1
      it22 = it2+1
      lag_txt = "("+corr_yr1+"-"+corr_yr2+") "+ice_var+":("+(corr_yr1+1)+"-"+(corr_yr2+1)+") "+var_name
   end if

   do i=0,ncases-1
      iLE1 = i*nyr_corr
      iLE2 = iLE1 + nyr_corr - 1

      f1 = addfile(fice(i),"r")
      f2 = addfile(fXLim(i),"r")
      tmpai = f1->$ice_var$(it1:it2,:shj-1,:)
      tmpXLim = f2->$var_name$(it21:it22,:shj-1,:)

      var1(iLE1:iLE2,:,:) = (/ tmpai /)
      var2(iLE1:iLE2,:,:) = (/ tmpXLim /)
   end do

   r = escorc_n(var1,var2,0,0)
   r@_long_name = "Pearsons linear correlation coefficient "+lag_txt
   r!0 = "nj"
   r!1 = "ni"

;   var1_st = dim_standardize_n(var1,0,0)				; standardize variables for regression coefficient
;   var2_st = dim_standardize_n(var2,0,0)

;   var1!0 = "case"
;   var1!1 = "nj"
;   var1!2 = "ni"

;   var2!0 = "case"
;   var2!1 = "nj"
;   var2!2 = "ni"

;   rc = regCoef(var1_st(nj|:,ni|:,case|:),var2(nj|:,ni|:,case|:))
;   rc@_long_name = "Regression coefficient "+lag_txt+" (standardized data)"
;   rc!0 = "nj"
;   rc!1 = "ni"

   system("/bin/rm -f "+fcorr)
   setfileoption("nc","Format","NetCDF4")
   fout = addfile(fcorr,"c")
   setfileoption(fout,"DefineMode",True)

   file_title = "linear correlation coefficient between "+season1_txt+" "+ice_var+" and "+season2_txt+" "+var_name+" for CESM2-LE"
   fileAtt = True
   fileAtt@creation_date = systemfunc("date")
   fileAtt@program = systemfunc("pwd")+"/"+get_script_name()
   fileAtt@title = file_title
   fileattdef(fout,fileAtt)

   filedimdef(fout,dimNames,dimSizes,dimUnlim)

   filevardef(fout,"TLAT",typeof(TLAT),getvardims(TLAT))
   filevardef(fout,"TLON",typeof(TLON),getvardims(TLON))
   filevardef(fout,"r",typeof(r),getvardims(r))
;   filevardef(fout,"rc",typeof(rc),getvardims(rc))

   filevarattdef(fout,"TLAT",TLAT)
   filevarattdef(fout,"TLON",TLON)
   filevarattdef(fout,"r",r)
;   filevarattdef(fout,"rc",rc)

   fout->TLAT= (/ TLAT/)
   fout->TLON= (/ TLON/)
   fout->r = r
;   fout->rc = rc
end
