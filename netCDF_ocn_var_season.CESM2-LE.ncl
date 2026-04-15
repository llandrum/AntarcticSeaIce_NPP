; Creates timeseries of seasonal, annual or monthly ocn variable for CESM2-LE and saves the by simulation.
; Script takes into account that data were saved by decade....
; LLandrum
; September 2025 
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
;   var_name = "sp_Fe_lim_surf"
   var_name = "photoC_TOT_zint"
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

   case2process = "SSP"			; "HIST" or "SSP"
;   case2process = "HIST"                        ; "HIST" or "SSP"
   case1 = hist_case
   case2 = ssp_case

   ncases = dimsizes(case_numbers)

   case1_yr1 = ispan(1850,2010,10)
   case1_yr2 = case1_yr1+9
   ndec1 = dimsizes(case1_yr1)
   case1_yr2(ndec1-1) = 2014

   case2_yr1 = ispan(2015,2095,10)
   case2_yr2 = case2_yr1 + 9
   ndec2 = dimsizes(case2_yr1)
   case2_yr2(ndec2-1) = 2100

   syr1_1 = sprinti("%0.4i", case1_yr1)
   syr2_1 = sprinti("%0.4i", case1_yr2)
 
   syr1_2 = sprinti("%0.4i", case2_yr1)
   syr2_2 = sprinti("%0.4i", case2_yr2)
 
   tseries_dir = "/glade/campaign/cgd/cesm/CESM2-LE/ocn/proc/tseries/month_1/"+var_name+"/"
   out_dir = "/glade/derecho/scratch/landrum/CESM2-LE/ocn/"+var_name+"/"

   month_names = (/"JAN","FEB","MAR","APR","MAY","JUN","JUL","AUG","SEP","OCT","NOV","DEC"/)
   season = "JFM"			; three month season or ANN
;   season = 1				; 0-11 or three month season or ANN
; ==============================================================

   if (case2process.eq."HIST") then
      case = case1
      case_yr1 = case1_yr1
      case_yr2 = case1_yr2
      ndec = ndec1
      syr1 = syr1_1
      syr2 = syr2_1
   else
      case = case2
      case_yr1 = case2_yr1   
      case_yr2 = case2_yr2
      ndec = ndec2
      syr1 = syr1_2
      syr2 = syr2_2
   end if
;-------------------------------------------------------------------------
; get ice variable then calculate stats, saving files along the way
;-----------------------------------------------------------------------
   nyear = case_yr2(ndec-1) - case_yr1(0) + 1
   if (typeof(season).eq."integer") then
      fseason = out_dir+case+".pop.h."+var_name+"."+month_names(season)+"."+case_yr1(0)+"01-"+case_yr2(ndec-1)+"12.nc"
      print("Calculating for "+month_names(season)+" "+var_name)
   else
      fseason = out_dir+case+".pop.h."+var_name+"."+season+"."+case_yr1(0)+"01-"+case_yr2(ndec-1)+"12.nc"
      print("Calculating for "+season+" "+var_name)
   end if
   do i=0,ncases-1
      fdata = tseries_dir+case(i)+".pop.h."+var_name+"."+syr1+"01-"+syr2+"12.nc" 
      print("calculating for "+case(i))

      if (i.eq.0) then
         f      = addfile (fdata(0), "r")         ; get grid info and create variable arrays
         TLAT = f->TLAT
         TLONG = f->TLONG
         TAREA = f->TAREA
         ndim = dimsizes(TAREA)
         nlat = ndim(0)
         nlon = ndim(1)
         tmp = f->$var_name$

         ocn_var = new((/nyear,nlat,nlon/),float)
         ocn_var!0 = "year"
         ocn_var!1 = "nlat"
         ocn_var!2 = "nlon"
         copy_VarAtts(tmp,ocn_var)

         dimNames = (/"year","nlat","nlon"/)
         dimSizes = (/nyear,nlat,nlon/)
         dimUnlim = (/True,False,False/)
         delete(tmp)
      end if

      do id=0,ndec-1
         f = addfile(fdata(id),"r")
         iy1 = case_yr1(id) - case_yr1(0)
         iy2 = case_yr2(id) - case_yr1(0)
         tmp = f->$var_name$

         if (typeof(season).eq."integer") then
            ocn_var(iy1:iy2,:,:) = (/ tmp(season::12,:,:) /)
         else
            if (season.eq."ANN") then
               ocn_var(iy1:iy2,:,:) = (/ month_to_annual(tmp,1) /)
            else
               ocn_var(iy1:iy2,:,:) = (/ month_to_season(tmp,season) /)
            end if
         end if

         delete(tmp)
      end do					; end do id

      system("/bin/rm -f "+fseason(i))
      setfileoption("nc","Format","NetCDF4")
      fout = addfile(fseason(i),"c")
      setfileoption(fout,"DefineMode",True)

      if (typeof(season).eq."integer") then
         file_title = month_names(season)+" "+var_name+" mean for case: "+case(i)
      else
         file_title = season+" "+var_name+" mean for case: "+case(i)
      end if
      fileAtt = True
      fileAtt@creation_date = systemfunc("date")
      fileAtt@program = systemfunc("pwd")+"/"+get_script_name()
      fileAtt@title = file_title
      fileattdef(fout,fileAtt)

      filedimdef(fout,dimNames,dimSizes,dimUnlim)

      filevardef(fout,"TLAT",typeof(TLAT),getvardims(TLAT))
      filevardef(fout,"TLONG",typeof(TLONG),getvardims(TLONG))
      filevardef(fout,"TAREA",typeof(TAREA),getvardims(TAREA))
      filevardef(fout,var_name,typeof(ocn_var),getvardims(ocn_var))

      filevarattdef(fout,"TLAT",TLAT)
      filevarattdef(fout,"TLONG",TLONG)
      filevarattdef(fout,"TAREA",TAREA)
      filevarattdef(fout,var_name,ocn_var)

      fout->TLAT= (/ TLAT/)
      fout->TLONG= (/ TLONG/)
      fout->TAREA = (/ TAREA /)
      fout->$var_name$ = (/ ocn_var /)
   end do 						; end do i
end
