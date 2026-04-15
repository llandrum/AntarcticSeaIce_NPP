; Calculates first 4 moments (mean, variance, skewness, kurtosis) and minimum and maximum for n-yr
; running mean seasonal 
; CESM2-LE sea ice output for user specified variable, season and years and saves to netCDF file.
; Script assumes seasonal timeseries of aice for each simulation has already been 
; calculated (see script netCDF_aice_seasonal.CESM2-LE.ncl).
;
; LLandrum
; April 2025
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
   var_name = "aice"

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

   syr1_1 = sprinti("%0.4i", case1_yr1)
   syr2_1 = sprinti("%0.4i", case1_yr2)

   syr1_2 = sprinti("%0.4i", case2_yr1)
   syr2_2 = sprinti("%0.4i", case2_yr2)

   data_dir = "your_input_data_directory/"+var_name+"/"
   out_dir = "your_output_data_directory/"+var_name+"/"
   
;   nyr_stats = 30
;   yr1_last = 2100 - nyr_stats + 1
   yr1_stats = 1979
;   yr1_stats = ispan(1850,yr1_last,1)
;   yr2_stats = yr1_stats+nyr_stats-1
   yr2_stats = 2020
   nyr_stats = yr2_stats - yr1_stats + 1

   nstats = dimsizes(yr1_stats)
   sstat_dates = sprinti("%0.4i",yr1_stats) + "-"+sprinti("%0.4i",yr2_stats)

   month_names = (/"JAN","FEB","MAR","APR","MAY","JUN","JUL","AUG","SEP","OCT","NOV","DEC"/)
   season = "JJA"                      ; three month season or ANN
;   season = 7                           ; 0-11 or three month season or ANN
   if (typeof(season).eq."integer") then
      season_txt = month_names(season)
   else
      season_txt = season
   end if
   print("Calculating for "+season_txt)
; ==============================================================

;-------------------------------------------------------------------------
; get ice variable then calculate stats, saving files along the way
;-----------------------------------------------------------------------
   ntot = nyr_stats*ncases

   ftmp = data_dir+case1(0)+".cice.h."+var_name+"."+season_txt+"."+case1_yr1+"01-"+case1_yr2+"12.nc"

   f      = addfile (ftmp, "r")         ; get grid info and create variable arrays
   TLAT = f->TLAT
   TLON = f->TLON
   tarea = f->tarea
   ndim = dimsizes(tarea)
   nj = ndim(0)
   ni = ndim(1)
   tmp = f->$var_name$(0,0,0)                 ; for units

   var = new((/ntot,nj,ni/),float)
;   var!0 = "year"
   var!1 = "nj"
   var!2 = "ni"

   stats = new((/nstats,4,nj,ni/),float)
   stats!0 = "year"
   stats!1 = "moment"
   stats!2 = "nj"
   stats!3 = "ni"
   moment = ispan(1,4,1)
   stats&moment = moment
   stats@units = tmp@units

   min_yearly = new((/nstats,nj,ni/),float)
   min_yearly!0 = "year"
   min_yearly!1 = "nj"
   min_yearly!2 = "ni"
   min_yearly@units = tmp@units

   max_yearly = min_yearly
   min_nyr_stats = min_yearly
   max_nyr_stats = min_yearly

   delete(tmp)

   statLabel = (/"Mean","Var","Skew","Kurtosis"/)
   statLabel!0 = "moment"
   statLabel&moment = moment

   dimNames = (/"year","moment","nj","ni"/)
   dimSizes = (/nstats,4,nj,ni/)
   dimUnlim = (/True,False,False,False/)

   fstats = out_dir+"CESM2-LE."+ncases+"sim."+season_txt+"_"+var_name+"."+nyr_stats+"yr_stats."+yr1_stats(0)+"-"+yr2_stats(nstats-1)+".nc"

   do is=0,nstats-1
      print("Calculating "+nyr_stats+" yr stats for year: "+yr1_stats(is))
      ncase_flag = 1                                                     ; assume one case spans entire decade
      if (yr2_stats(is).le.case1_yr2) then                            ; end yr before end of case 1
         case_yr1 = case1_yr1
         fdata = data_dir+case1+".cice.h."+var_name+"."+season_txt+"."+case1_yr1+"01-"+case1_yr2+"12.nc"
      else
         if (yr1_stats(is).ge.case2_yr1) then                        ; start year for stats after first year of ssp case
            fdata = data_dir+case2+".cice.h."+var_name+"."+season_txt+"."+case2_yr1+"01-"+case2_yr2+"12.nc"
            case_yr1 = case2_yr1
         else                                                         ; decade starts in case1 and ends in case2
            ncase_flag = 2                                            ; one case does not spans entire decade
            fdata = data_dir+case1+".cice.h."+var_name+"."+season_txt+"."+case1_yr1+"01-"+case1_yr2+"12.nc"
            fdata_next = data_dir+case2+".cice.h."+var_name+"."+season_txt+"."+case2_yr1+"01-"+case2_yr2+"12.nc"
            case_yr1 = case1_yr1
            case_yr2 = case1_yr2
            case_yr1_next = case2_yr1
         end if
      end if

      iLE1 = (yr1_stats(is) - case_yr1)

      do i=0,ncases-1
         j1 = i*nyr_stats

         f = addfile(fdata(i),"r")

         if (ncase_flag.eq.1) then
            j2 = j1 + nyr_stats - 1
            iLE2 = iLE1 + nyr_stats - 1
            var(j1:j2,:,:) = (/ f->$var_name$(iLE1:iLE2,:,:) /)
         else
            nyr1 = case_yr2 - yr1_stats(is) + 1
            j2 = j1 + nyr1 - 1
            iLE2 = iLE1 + nyr1 - 1
            var(j1:j2,:,:) = (/ f->$var_name$(iLE1:iLE2,:,:) /)

            f      = addfile (fdata_next(i), "r")
            j2 = j1 + nyr_stats - 1
            j1 = j1 + nyr1
            iLE2 = yr2_stats(is) - case_yr1_next
            var(j1:j2,:,:) = (/ f->$var_name$(:iLE2,:,:) /)
         end if
      end do

      stats(is,:,:,:) = (/ dim_stat4_n(var,0) /)
      min_yearly(is,:,:) = (/ dim_min_n(var(0::ncases,:,:),0) /)				; min from all cases for single year
      max_yearly(is,:,:) = (/ dim_max_n(var(0::ncases,:,:),0) /)				; max from all cases for single year

      min_nyr_stats(is,:,:) = (/ dim_min_n(var,0) /)				; minimum over entire nyr-stats period
      max_nyr_stats(is,:,:) = (/ dim_max_n(var,0) /)				; maximum over entire nyr-stats period
   end do 							; end is

   system("/bin/rm -f "+fstats)
   setfileoption("nc","Format","NetCDF4")
   fout = addfile(fstats,"c")
   setfileoption(fout,"DefineMode",True)

   file_title = "LE ensemble: 4 moments of statistics for "+nyr_stats+" of "+season_txt+" "+var_name
   fileAtt = True
   fileAtt@creation_date = systemfunc("date")
   fileAtt@program = systemfunc("pwd")+"/"+get_script_name()
   fileAtt@title = file_title
   fileattdef(fout,fileAtt)

   filedimdef(fout,dimNames,dimSizes,dimUnlim)

   filevardef(fout,"TLAT",typeof(TLAT),getvardims(TLAT))
   filevardef(fout,"TLON",typeof(TLON),getvardims(TLON))
   filevardef(fout,"tarea",typeof(tarea),getvardims(tarea))
   filevardef(fout,"stats",typeof(stats),getvardims(stats))
   filevardef(fout,"min_yearly",typeof(min_yearly),getvardims(min_yearly))
   filevardef(fout,"max_yearly",typeof(max_yearly),getvardims(max_yearly))
   filevardef(fout,"min_nyr_stats",typeof(min_nyr_stats),getvardims(min_nyr_stats))
   filevardef(fout,"max_nyr_stats",typeof(max_nyr_stats),getvardims(max_nyr_stats))
   filevardef(fout,"statLabel",typeof(statLabel),getvardims(statLabel))

   filevarattdef(fout,"TLAT",TLAT)
   filevarattdef(fout,"TLON",TLON)
   filevarattdef(fout,"tarea",tarea)
   filevarattdef(fout,"stats",stats)
   filevarattdef(fout,"min_yearly",min_yearly)
   filevarattdef(fout,"max_yearly",max_yearly)
   filevarattdef(fout,"min_nyr_stats",min_nyr_stats)
   filevarattdef(fout,"max_nyr_stats",max_nyr_stats)

   fout->TLAT= (/ TLAT/)
   fout->TLON= (/ TLON/)
   fout->tarea = (/ tarea /)
   fout->stats = (/ stats/)
   fout->min_yearly = (/ min_yearly /)
   fout->max_yearly = (/ max_yearly /)
   fout->min_nyr_stats = (/ min_nyr_stats /)
   fout->max_nyr_stats = (/ max_nyr_stats /)
   fout->statLabel = (/ statLabel /)
end
