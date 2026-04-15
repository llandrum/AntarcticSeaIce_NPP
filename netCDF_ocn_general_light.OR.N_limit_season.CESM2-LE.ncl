; Calculates the seasonal depth-integrated total C (diat, diaz, sp) light or nutrient limitation
; including user specified variabiles (e.g. for polar regions ignoring diaz).
;
; User specifies season, years
; Script takes into account that data were saved by decade....
; LLandrum
; March 2025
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
   Xlim = "light"			; light or N
   var_short = (/"diat","sp"/)
   nvar = dimsizes(var_short)
   var = var_short+"C"
   zint = 150.                                  ; meters
   var_ftxt = var(0)+"_"+var(1)+"_zint_"+zint+"m_"+Xlim+"_lim"

   var_lim = var_short+"_"+Xlim+"_lim_surf"
   out_var = var(0)+"_"+var(1)+"_zint_gen_"+Xlim+"_lim"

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

;   case2process = "SSP"			; "HIST" or "SSP"
   case2process = "HIST"                        ; "HIST" or "SSP"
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
 
   tseries_dir = "your_data_directory/"+var+"/"
   tseries_Xlim_dir = "your_data_directory/"+var_lim+"/"
   out_dir = "your_output_data_directory/"+Xlim+"_limit/monthly/"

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
      fseason = out_dir+case+".pop.h."+var_ftxt+"."+month_names(season)+"."+case_yr1(0)+"01-"+case_yr2(ndec-1)+"12.nc"
      print("Calculating for "+month_names(season))
   else
      fseason = out_dir+case+".pop.h."+var_ftxt+"."+season+"."+case_yr1(0)+"01-"+case_yr2(ndec-1)+"12.nc"
      print("Calculating for "+season)
   end if

   do i=0,ncases-1
      fdata1 = tseries_dir(0)+case(i)+".pop.h."+var(0)+"."+syr1+"01-"+syr2+"12.nc" 
      fdata2 = tseries_dir(1)+case(i)+".pop.h."+var(1)+"."+syr1+"01-"+syr2+"12.nc"
      fllimdata1 = tseries_Xlim_dir(0)+case(i)+".pop.h."+var_lim(0)+"."+syr1+"01-"+syr2+"12.nc"
      fllimdata2 = tseries_Xlim_dir(1)+case(i)+".pop.h."+var_lim(1)+"."+syr1+"01-"+syr2+"12.nc"
      print("calculating general "+Xlim+" limitation for "+nvar+" variables for "+case(i))

      if (i.eq.0) then
         f1      = addfile (fdata1(0), "r")         ; get grid info and create variable arrays
         TLAT = f1->TLAT
         TLONG = f1->TLONG
         TAREA = f1->TAREA
         ndim = dimsizes(TAREA)
         nlat = ndim(0)
         nlon = ndim(1)
         tmp = f1->$var(0)$

         z_bot = f1->z_w_bot
         if (z_bot@units.eq."centimeters") then
            print("depth in centimeters, changing to meters")
            z_bot = 0.01*z_bot
         else
            print("depth in"+z_bot@units)
         end if
         z_ind = ind(z_bot.le.zint)
         nz = dimsizes(z_ind)
         z_last = z_ind(nz-1)
         dz = f1->dz(:nz-1)
         if (dz@units.eq."centimeters") then
            print("grid thickness in centimeters, changing to meters")
            dz = 0.01*dz
         else
            print("grid thickness in"+dz@units)
         end if
         dz0 = dz(0)
         tmpdz = ind(dz.ne.dz0)

         if (.not.ismissing(tmpdz)) then
            print("Script assumes layers up to "+zint+" m are equal thickness and they are NOT. Fix!!")
            return
         else				; will have to fix and change script if using over depths that have non-constant dz
            dz_tot = nz*dz0
            delete(dz)
         end if
 
         tmpvar = f1->$var(0)$(0,0,0,0)
         var_long_name1 = tmpvar@long_name
         delete(tmpvar)
         f2      = addfile (fdata2(0), "r")         ; get grid info and create variable arrays
         tmpvar = f2->$var(1)$(0,0,0,0)
         var_long_name2 = tmpvar@long_name
         delete(tmpvar)
        
         lim_var_zint_season = new((/nyear,nlat,nlon/),float)
         lim_var_zint_season!0 = "year"
         lim_var_zint_season!1 = "nlat"
         lim_var_zint_season!2 = "nlon"
         copy_VarAtts(tmp,lim_var_zint_season)
         lim_var_zint_season@units = "fraction"
         lim_var_zint_season@long_name = Xlim+" limited ("+var_long_name1+" + "+var_long_name2+") integrated over top "+zint+" m"

         dimNames = (/"year","nlat","nlon"/)
         dimSizes = (/1,nlat,nlon/)
         dimUnlim = (/True,False,False/)
         delete(tmp)
      end if
      do id=0,ndec-1
         f1 = addfile(fdata1(id),"r")
         f2 = addfile(fdata2(id),"r")
         iy1 = case_yr1(id) - case_yr1(0)
         iy2 = case_yr2(id) - case_yr1(0)
         tmpD = f1->$var(0)$(:,:nz-1,:,:)
         tmpC1 = tmpD(:,0,:,:)				; metadata
         tmpC1 = (/ dim_sum_n(tmpD,1) /)

         tmpD = f2->$var(1)$(:,:nz-1,:,:)
         tmpC2 = tmpD(:,0,:,:)                           ; metadata
         tmpC2 = (/ dim_sum_n(tmpD,1) /)

         delete(tmpD)

         f3 = addfile(fllimdata1(id),"r")
         tmplim1 = f3->$var_lim(0)$
         tmpLL1 = tmpC1
         tmpLL1 = (/ tmplim1*tmpC1 /)

         f4 = addfile(fllimdata2(id),"r")
         tmplim2 = f4->$var_lim(1)$
         tmpLL2 = tmpC2
         tmpLL2 = (/ tmplim2*tmpC2 /)

         tmp = tmpC1
         tmp = (/ (tmpLL1+tmpLL2)/(tmpC1+tmpC2) /)

         if (typeof(season).eq."integer") then
            lim_var_zint_season(iy1:iy2,:,:) = (/ tmp(season::12,:,:) /)
         else
            if (season.eq."ANN") then
               lim_var_zint_season(iy1:iy2,:,:) = (/ month_to_annual(tmp,1) /)
            else
               lim_var_zint_season(iy1:iy2,:,:) = (/ month_to_season(tmp,season) /)
            end if
         end if

         delete(tmpC1)
         delete(tmpC2)
         delete(tmpLL1)
         delete(tmpLL2)
         delete(tmplim1)
         delete(tmplim2)
         delete(tmp)
      end do					; end do id

      system("/bin/rm -f "+fseason(i))
      setfileoption("nc","Format","NetCDF4")
      fout = addfile(fseason(i),"c")
      setfileoption(fout,"DefineMode",True)

      if (typeof(season).eq."integer") then
         file_title = month_names(season)+" depth integrated ("+zint+"m) "+Xlim+"-limited "+var+" mean for case: "+case(i)
      else
         file_title = season+" depth integrated ("+zint+"m) "+Xlim+"-limited "+var+" mean for case: "+case(i)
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
      filevardef(fout,out_var,typeof(lim_var_zint_season),getvardims(lim_var_zint_season))

      filevarattdef(fout,"TLAT",TLAT)
      filevarattdef(fout,"TLONG",TLONG)
      filevarattdef(fout,"TAREA",TAREA)
      filevarattdef(fout,out_var,lim_var_zint_season)

      fout->TLAT= (/ TLAT/)
      fout->TLONG= (/ TLONG/)
      fout->TAREA = (/ TAREA /)
      fout->$out_var$ = (/ lim_var_zint_season /)
   end do 						; end do i
end
