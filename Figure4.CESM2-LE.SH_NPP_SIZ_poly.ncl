; Figure 4 for GRL paper
; Plots:
; 1: CESM2-LE ens avg NPP climatology and std within the SIZ and polynya zones
; for different (user-defined) time periods.
; 2. SIZ (sea ice zone) mask used in above panels
; 3. heatmap of SON polynyas
;
; LLandrum
; September 2025
;***************************************************************************
load "/glade/u/home/landrum/ncl/landrum_util.ncl"

begin
   poly_type = "coastal" 				; coastal or OW (open water)
   poly_min = 0.1					; minimum fraction of time classified as a polynya

   CESM2_hist_case = "b.e21.BHISTcmip6.f09_g17.LE2-"
   CESM2_ssp_case =  "b.e21.BSSP370cmip6.f09_g17.LE2-"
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
   nsim = dimsizes(hist_case)

   poly_min = poly_min*int2flt(nsim)

   case1 = hist_case
   case2 = ssp_case

   threshold = 85.
   var_name = "aice"
   var_units = "%"
   var_title = var_name
   var_title = "SIC"
   nthresh = dimsizes(threshold)
   ncases = dimsizes(case_numbers)

   case1_yr1 = 1850
   case1_yr2 = 2014
   case2_yr1 = 2015
   case2_yr2 = 2100
   nyr2 = case2_yr2 - case2_yr1 + 1

   SIZ_season = "JJA"
   SIZ_sic = 85.
   SIZ_clim_yr1 = 1979
   SIZ_clim_yr2 = 2020
   SIZ_nyr_clim = SIZ_clim_yr2 - SIZ_clim_yr1 + 1
   poly_season = "SON"
   mask_type = "annual" 						; only "clim" (static mask) for now...later may add "annual" (non-static mask)
   plot_yr1 = 1851
   plot_yr2 = 2100

   lag = -1
   m1_lag0 = 8                                           ; first moth to lag NPP by 0
   m2_lag0 = 11                                          ; last month to lag NPP by 0 from polynya area

   clim_yr1 = (/2000,2090/)
   clim_yr2 = (/2009,2099/)
   nyrs_clim = (clim_yr2 - clim_yr1) + 1
   nclim = dimsizes(clim_yr1)

   datadir = "your_input_data_directory/"
   datadir_poly = datadir+"polynyas/"+var_name+"/"
   datadir2 = datadir+"polynyas/monthly/"+var_name+"/"

   month_names = (/"JAN","FEB","MAR","APR","MAY","JUN","JUL","AUG","SEP","OCT","NOV","DEC"/)
   month_init = (/"J","F","M","A","M","J","J","A","S","O","N","D"/)
   days_per_month = (/31,28,31,30,31,30,31,31,30,31,30,31/)

   ip1 = (plot_yr1 - case1_yr1)*12
   ip2 = (plot_yr2 - case2_yr1 + 1)*12 -1

   iy1 = (case1_yr2 - plot_yr1)
   im1 = (iy1 + 1)*12 - 1
 
   fNPP_hist = datadir+"SIZ_NPP_SH_regions_"+case1+"."+SIZ_season+"_"+SIZ_clim_yr1+"-"+SIZ_clim_yr2+"."+case1_yr1+"01-"+case1_yr2+"12.nc"
   fNPP_ssp = datadir+"SIZ_NPP_SH_regions_"+case2+"."+SIZ_season+"_"+SIZ_clim_yr1+"-"+SIZ_clim_yr2+"."+case2_yr1+"01-"+case2_yr2+"12.nc"
   fclim = datadir+"CESM2-LE."+ncases+"sim."+SIZ_season+"_aice."+SIZ_nyr_clim+"yr_stats."+SIZ_clim_yr1+"-"+SIZ_clim_yr2+".nc"
   faice = datadir+"CESM2-LE."+ncases+"sim."+poly_season+"_aice."+nyrs_clim(0)+"yr_stats."+case1_yr1+"-"+case2_yr2+".nc"

   thresh_txt = var_name+"_"+threshold+var_units+"thresh"

   fpoly_HIST = datadir2+"CESM2-LE.BHISTcmip6."+nsim+"sim."+thresh_txt+".polynya_sh."+case1_yr1+"01-"+case1_yr2+"12.nc"
   fpoly_SSP = datadir2+"CESM2-LE.SSP370."+nsim+"sim."+thresh_txt+".polynya_sh."+case2_yr1+"01-"+case2_yr2+"12.nc"

   if (mask_type.eq."clim") then
      case1_yr1_poly = case1_yr1
      psout = get_script_prefix_name()+".clim_"+poly_season+"_polynya"
   else
      case1_yr1_poly = case1_yr1 + 1
      psout = get_script_prefix_name()+"."+poly_season+"_polynya"
   end if
   ipoly1 = (plot_yr1 - case1_yr1_poly)*12
;-------------------------------------------------------------------------------------------
; NPP climatology
;------------------------------------------------------------------------------------------
  NPP_clim = new((/nclim,nthresh+1,12/),float)
  month = ispan(1,12,1)
  NPP_clim_std = NPP_clim
  reg_avg_NPP_clim = NPP_clim
  reg_avg_NPP_clim_std = NPP_clim_std

;-------------------------------------------------------------------------------------------
; NPP timeseries
;------------------------------------------------------------------------------------------

   nyr = plot_yr2 - plot_yr1 + 1
   nmnth = 12*nyr
   year = ispan(plot_yr1,plot_yr2,1)

   var_name1 = "SIZ_NPP_mo_sh"
   var_name2 = "poly_NPP_mo_sh"
   var_name3 = "coastal_polynyas_area_mo_sh"
   var_name4 = "ncoastal_polynyas_mo_sh"
;---------------------------------------------------------------------------------------------------------------
; read in SIZ NPP first.... all of it then make climatological NPP
;---------------------------------------------------------------------------------------------------------------
    NPP_all = new((/ncases,nmnth/),float)
    do i=0,ncases-1
      f1 = addfile(fNPP_hist(i),"r")
      f2 = addfile(fNPP_ssp(i),"r")

      tmp_hist_NPP = f1->$var_name1$(ip1:)
      tmp_ssp_NPP = f2->$var_name1$(:ip2)

      NPP_all(i,:im1) = tmp_hist_NPP
      NPP_all(i,im1+1:) = tmp_ssp_NPP
  end do				; i case
  SIZ_area = f1->region_area(0)                                           ; sh total area - same for all ens members as using climatological ens mean
;  print("SIZ area = "+SIZ_area)
  do ic=0,nclim-1
     i1 = (clim_yr1(ic) - plot_yr1)*12
     i2 = (clim_yr2(ic) - plot_yr1+1)*12 - 1
     tmpNPP_all = reshape(NPP_all(:,i1:i2),(/ncases,nyrs_clim(ic),12/))
     NPP_clim(ic,0,:) = (/ dim_avg_n(dim_avg_n(tmpNPP_all,0),0) /)
     do im=0,11                                                 ; want std over all sim?
        NPP_clim_std(ic,0,im) = stddev(tmpNPP_all(:,:,im))
     end do
     delete(tmpNPP_all)
  end do				; ic nclim
  reg_avg_NPP_clim(:,0,:) = NPP_clim(:,0,:)/SIZ_area
  reg_avg_NPP_clim_std(:,0,:) = NPP_clim_std(:,0,:)/SIZ_area

  print("SIZ area = "+SIZ_area)

;---------------------------------------------------------------------------------------------------------------
; now read in ensemble polynya maps...
;---------------------------------------------------------------------------------------------------------------

   poly_var_name = "ens_n"+poly_type+"_polynyas"
   f1 = addfile(fpoly_HIST,"r")
   tmp = f1->$poly_var_name$(0,:,:)
   dims = dimsizes(tmp)
   nj = dims(0)
   ni = dims(1)
   delete(tmp)

   poly_map = new((/nclim,nj,ni/),float)
   do ic=0,nclim-1
      if (clim_yr2(ic).le.case1_yr2) then			; all BHIST
         ic1 = (clim_yr1(ic)-case1_yr1)*12
         ic2 = (clim_yr2(ic)-case1_yr1 + 1)*12 - 1
         f1 = addfile(fpoly_HIST,"r")
         tmp_poly = int2flt(f1->$poly_var_name$(ic1:ic2,:,:))
      else
         if (clim_yr1(ic).ge.case2_yr1) then			; all SSP
            ic1 = (clim_yr1(ic)-case2_yr1)*12
            ic2 = (clim_yr2(ic)-case2_yr1 + 1)*12 - 1
            f1 = addfile(fpoly_SSP,"r")
            tmp_poly = int2flt(f1->$poly_var_name$(ic1:ic2,:,:))
         else							; BHIST and SSP
            ic1 = (clim_yr1(ic)-case1_yr1)*12
            f1 = addfile(fpoly_HIST,"r")

            ic2 = nyrs_clim(ic)*12 - 1
            tmp_poly = int2flt(f1->$poly_var_name$(:ic2,:,:))

            im = (case1_yr2 - clim_yr1(ic) + 1)*12 - 1
            tmp_poly(:im,:,:) = int2flt(f1->$poly_var_name$(ic1:,:,:))
            ic2 = (clim_yr2(ic)-case2_yr1+1)*12 - 1
            f1 = addfile(fpoly_SSP,"r")
            tmp_poly(im+1:,:,:) = int2flt(f1->$poly_var_name$(:ic2,:,:))
         end if
      end if
      poly_map(ic,:,:) = (/ dim_avg_n(month_to_season(tmp_poly,poly_season),0) /)
   end do
;---------------------------------------------------------------------------------------------------------------
; now read in polynya area and polynya area NPP....
;---------------------------------------------------------------------------------------------------------------
   year2 = ispan(case1_yr1,plot_yr2,1)
   parea_coastal = new((/ncases,nthresh,(nyr+1)/),float)
   parea_coastal!0 = "case"
   parea_coastal!1 = "threshold"
   parea_coastal!2 = "year"
   parea_coastal&year = year2

   np_coastal = parea_coastal

   do ith=0,nthresh-1
      th_data = datadir_poly(ith)+"/coastal_polynya_NPP_SH_regions_"
      if (mask_type.eq."clim") then
         fpolyNPP_hist = th_data+case1+"."+poly_season+"_"+mask_type+"."+var_name(ith)+"_"+threshold(ith)+var_units(ith)+"thresh."+case1_yr1+"-"+case1_yr2+".nc"
         fpolyNPP_ssp = th_data+case2+"."+poly_season+"_"+mask_type+"."+var_name(ith)+"_"+threshold(ith)+var_units(ith)+"thresh."+case2_yr1+"-"+case2_yr2+".nc"
      else
         fpolyNPP_hist = th_data+case1+"."+poly_season+"."+var_name(ith)+"_"+threshold(ith)+var_units(ith)+"thresh."+case1_yr1_poly+"-"+case1_yr2+".nc"
         fpolyNPP_ssp = th_data+case2+"."+poly_season+"."+var_name(ith)+"_"+threshold(ith)+var_units(ith)+"thresh."+case2_yr1+"-"+case2_yr2+".nc"
      end if

      if (mask_type.eq."clim") then
         f1 = addfile(fpolyNPP_hist(0),"r")
         if (ith.eq.0) then
            parea = f1->region_area(:nthresh-1)                                           ; metadata
         end if
         parea(ith) = f1->region_area(0)			; CHECK
      else
         if (ith.eq.0) then
            parea_all = new((/ncases,nyr+1/),float)				; for use with climatologies
         end if
      end if

      fpolynya_hist = datadir2(ith)+"pre_process/polynya_areas_SHregions_"+case1+"."+var_name(ith)+"_"+threshold(ith)+var_units(ith)+"thresh."+case1_yr1+"01-"+case1_yr2+"12.nc"
      fpolynya_ssp = datadir2(ith)+"pre_process/polynya_areas_SHregions_"+case2+"."+var_name(ith)+"_"+threshold(ith)+var_units(ith)+"thresh."+case2_yr1+"01-"+case2_yr2+"12.nc"

      do i=0,ncases-1
         f1 = addfile(fpolyNPP_hist(i),"r")
         f2 = addfile(fpolyNPP_ssp(i),"r")

         tmp_hist_NPP = f1->$var_name2$(ipoly1:)
         tmp_ssp_NPP = f2->$var_name2$(:ip2)

         NPP_all(i,:im1) = tmp_hist_NPP
         NPP_all(i,im1+1:) = tmp_ssp_NPP
         parea_all(i,:iy1+1) = f1->region_area(:,0)
         parea_all(i,iy1+2:) = f2->region_area(1:,0)

         f3 = addfile(fpolynya_hist(i),"r")
         f4 = addfile(fpolynya_ssp(i),"r")

         tmp_hist_parea = f3->$var_name3$
         tmp_hist_np = f3->$var_name4$

         tmp_ssp_parea = f4->$var_name3$
         tmp_ssp_np = f4->$var_name4$

         parea_coastal(i,ith,:iy1+1) = (/ month_to_season(tmp_hist_parea,poly_season) /)
         np_coastal(i,ith,:iy1+1) = (/ month_to_season(tmp_hist_np,poly_season) /)

         parea_coastal(i,ith,iy1+2:) = (/ month_to_season(tmp_ssp_parea,poly_season) /)
         np_coastal(i,ith,iy1+2:) = (/ month_to_season(tmp_ssp_np,poly_season) /)
      end do					; end i case

      do ic=0,nclim-1
         icy1 = clim_yr1(ic) - plot_yr1
         icy2 = clim_yr2(ic) - plot_yr1

         i1 = icy1*12
         i2 = (icy2+1)*12 - 1
         tmpNPP_all = reshape(NPP_all(:,i1:i2),(/ncases,nyrs_clim(ic),12/))
         NPP_clim(ic,ith+1,:) = (/ dim_avg_n(dim_avg_n(tmpNPP_all,0),0) /)
         do im=0,11                                                 ; want std over all sim?
            NPP_clim_std(ic,ith+1,im) = stddev(tmpNPP_all(:,:,im))
         end do

         if (mask_type.eq."annual") then
            tmpparea = tmpNPP_all
            do im=0,m1_lag0-1
               tmpparea(:,:,im) = parea_all(:,icy1:icy2)        ; lag -1
            end do
            do im=m1_lag0,m2_lag0
               tmpparea(:,:,im) = parea_all(:,icy1+1:icy2+1)          ; lag 0
            end do
 
            tmpreg = tmpNPP_all/tmpparea
            reg_avg_NPP_clim(ic,ith+1,:) = (/ dim_avg_n(dim_avg_n(tmpreg,0),0) /)
            do im=0,11
               reg_avg_NPP_clim_std(ic,ith+1,im) = stddev(tmpreg(:,:,im))
            end do 			; end im
         end if
         delete(tmpNPP_all)
         delete(tmpparea)
      end do                                ; ic nclim
      if (mask_type.eq."clim") then
         reg_avg_NPP_clim(:,ith+1,:) = NPP_clim(:,ith+1,:)/poly_area(ith)
         reg_avg_NPP_clim_std(:,ith+1,:) = NPP_clim_std(:,ith+1,:)/poly_area(ith)
      end if
  end do					; end ith threshold 

  NPP_clim = NPP_clim*1.e-4                                       ; converting climatology to Tg C/day
  NPP_clim = NPP_clim*12.
  NPP_clim_std = NPP_clim_std*1.e-4
  NPP_clim_std = NPP_clim_std*12.

  days_per_month3d = conform(NPP_clim,days_per_month,2)      ; convert from Tg C/day to Tg C/month
  NPP_clim = NPP_clim*days_per_month3d
  NPP_clim_std = NPP_clim_std*days_per_month3d

  reg_avg_NPP_clim = 12.*reg_avg_NPP_clim*1.e-3                           ; convert from mmol C/m2/day to gC/m2/day
  reg_avg_NPP_clim_std = 12.*reg_avg_NPP_clim_std*1.e-3                           ; convert from mmol C/m2/day to gC/m2/day

  parea_coastal = where(ismissing(parea_coastal),0.,parea_coastal)
  parea_coastal = parea_coastal*1.e+2                   ; converting from 10^11 m^2 to 10^3 km^2 for plotting purposes
  parea_coastal_ens_mn = dim_avg_n(parea_coastal,0)
  parea_coastal_ens_std = dim_stddev_n(parea_coastal,0)
  parea_coastal_ens_min = dim_min_n(parea_coastal,0)
  parea_coastal_ens_max = dim_max_n(parea_coastal,0)

  np_coastal = where(ismissing(np_coastal),0.,np_coastal)
  np_coastal_ens_mn = dim_avg_n(np_coastal,0)
  np_coastal_ens_std = dim_stddev_n(np_coastal,0)
  np_coastal_ens_min = dim_min_n(np_coastal,0)
  np_coastal_ens_max = dim_max_n(np_coastal,0)

  parea_coastal_ens_mn!1 = "year"
  parea_coastal_ens_mn&year = year2

  np_coastal_ens_mn!1 = "year"
  np_coastal_ens_mn&year = year2

  ANN_NPP_TOT = dim_sum_n(NPP_clim,2)
  do i=0,1
     print(ANN_NPP_TOT(i,:))
  end do

;-------------------------------------------------------------------------------------------
; change climatology month order such that starts in winter (July)
;------------------------------------------------------------------------------------------
  plot_month_names = month_names
  plot_month_names(:5) = month_names(6:)
  plot_month_names(6:) = month_names(:5)

  plot_month_init = month_init
  plot_month_init(:5) = month_init(6:)
  plot_month_init(6:) = month_init(:5)

  plot_NPP_clim = NPP_clim
  plot_NPP_clim(:,:,:5) = NPP_clim(:,:,6:)
  plot_NPP_clim(:,:,6:) = NPP_clim(:,:,:5)

  plot_NPP_clim_std = NPP_clim_std
  plot_NPP_clim_std(:,:,:5) = NPP_clim_std(:,:,6:)
  plot_NPP_clim_std(:,:,6:) = NPP_clim_std(:,:,:5)

  plot_NPP_clim!2 = "month"
  plot_NPP_clim&month = month

  avg_plot_NPP_clim = reg_avg_NPP_clim
  avg_plot_NPP_clim(:,:,:5) = reg_avg_NPP_clim(:,:,6:)
  avg_plot_NPP_clim(:,:,6:) = reg_avg_NPP_clim(:,:,:5)

  avg_plot_NPP_clim_std = reg_avg_NPP_clim_std
  avg_plot_NPP_clim_std(:,:,:5) = reg_avg_NPP_clim_std(:,:,6:)
  avg_plot_NPP_clim_std(:,:,6:) = reg_avg_NPP_clim_std(:,:,:5)

  avg_plot_NPP_clim!2 = "month"
  avg_plot_NPP_clim&month = month
;---------------------------------------------------------------------------------------------------------------
; get SIZ_aice_clim to plot aice and contour SIZ_mask
;---------------------------------------------------------------------------------------------------------------
  f1 = addfile(fclim,"r")

  SIZ_aice_clim = f1->stats(0,0,:nj-1,:)                           ; only one year in file and first stat is mean
  tlat = f1->TLAT(:nj-1,:)
  tlon = f1->TLON(:nj-1,:)

  if (max(SIZ_aice_clim).lt.1.1) then                                  ; if aice units are fraction then convert to %
     SIZ_aice_clim = 100.*SIZ_aice_clim
  end if

  SIZ_aice_clim = where((SIZ_aice_clim.lt.0.01).and.(tlat.ge.-69.),SIZ_aice_clim@_FillValue,SIZ_aice_clim)                              ; plotting purposes

  SIZ_aice_clim@lat2d = tlat
  SIZ_aice_clim@lon2d = tlon
  poly_map@lat2d = tlat
  poly_map@lon2d = tlon
;---------------------------------------------------------------------------------------------------------------
; get aice_clim to plot polynya heat map on aice
;---------------------------------------------------------------------------------------------------------------
  f1 = addfile(faice,"r")

;  tlat = f1->TLAT(:nj-1,:)
;  tlon = f1->TLON(:nj-1,:)
  aice_clim = new((/nclim,nj,ni/),float)
  
  do ic=0,nclim-1
     iy = clim_yr1(ic) - case1_yr1
     aice_clim(ic,:,:) = f1->stats(iy,0,:nj-1,:)                           ; only one year in file and first stat is mean
  end do

  if (max(aice_clim).lt.1.1) then                                  ; if aice units are fraction then convert to %
     aice_clim = 100.*aice_clim
  end if

  tlat3d = conform(aice_clim,tlat,(/1,2/))
  aice_clim = where((aice_clim.lt.0.01).and.(tlat3d.ge.-69.),aice_clim@_FillValue,aice_clim)                              ; plotting purposes

  aice_clim@lat2d = tlat
  aice_clim@lon2d = tlon
;************************************************
; plot ...
;************************************************
  wks  = gsn_open_wks("pdf",psout)             ; open a ps file
;  wks  = gsn_open_wks("png",psout)             ; open a ps file

  gsn_define_colormap(wks,"NCV_rainbow2")
;  colors = (/171,126,91/)
  colors = (/171,211,91/)
;  colors_poly = (/"dodgerblue4","black"/)
;  colors_poly = (/"chocolate1","brown"/)
  colors_poly = (/"brown","chocolate1"/)

  plot_TOT = new((/nclim/),graphic)
  plot_AVG = new((/nclim/),graphic)
  poly_clim = new((/nclim*2,nthresh+1/),graphic)
  plot_aice = new((/nclim/),graphic)
  plot_poly_map = new(nclim,graphic)

  one_clim_plot = new(nclim,graphic)

  indices = (/"a","b","c","d","e","f","g","h","i"/)

;----------------------------------------------------------------
; plot climatologies
;---------------------------------------------------------------
   res_clim = True                            ; res for stats plot
   res_clim@gsnDraw = False
   res_clim@gsnFrame = False

   res_clim@trXMinF = 1
   res_clim@tmXBMode      = "Explicit"                ; Define own tick mark labels.
   res_clim@tmXBValues    = ispan(1,12,1)
   res_clim@tmXBLabels    = plot_month_init

   res_clim@tiYAxisString= "TOT NPP (Tg C/month)"

   res_clim@vpHeightF= 0.4                    ; change aspect ratio of plot
   res_clim@vpWidthF = 0.8
   res_clim@xyMonoDashPattern = True

   res_clim@xyLineThicknessF = 3.0
   res_clim@xyLineColors = colors

   xp = new(2*12,float)
   xp(:11) = month
   xp(12:) = month(::-1)
   yp = new(2*12,float)

   gsres                   = True                        ; poly res
   gsres@gsFillOpacityF = 0.25
   gsres2                   = True                        ; poly res
   gsres2@gsFillOpacityF = 0.10

   attachres1 = True
   attachres2 = True
   attachres2@gsnAttachPlotsXAxis = True ; attaches along x-axis

   res_clim@gsnStringFontHeightF = 0.04
   res_clim@gsnRightString = ""

   do ic=0,nclim-1
      res_clim@gsnCenterString = ""
      res_clim@trYMaxF = 200.
      res_clim@gsnLeftString = indices(ic)+") NPP climatology ("+clim_yr1(ic)+"-"+clim_yr2(ic)+")"
      plot_TOT(ic) = gsn_csm_xy(wks,plot_NPP_clim&month,plot_NPP_clim(ic,:,:),res_clim)                                    ; have to use month 1-12 rather than 7-12,1-6 for Xaxis

      res_clim@gsnLeftString = ""
      if (ic.eq.0) then
         res_clim@tiYAxisString= "area avg NPP (g C/m2/month)"
      end if
      res_clim@gsnLeftString = ""
      res_clim@trYMaxF = 1.46
      res_clim@gsnRightString = ""
      plot_AVG(ic) = gsn_csm_xy(wks,plot_NPP_clim&month,avg_plot_NPP_clim(ic,:,:),res_clim)                                        ; have to use month 1-12 rather than 7-12,1-6 for Xaxis
      gsres@gsFillColor       = colors(0)
      yp(:11) = plot_NPP_clim(ic,0,:)+plot_NPP_clim_std(ic,0,:)
      yp(12:) = plot_NPP_clim(ic,0,::-1)-plot_NPP_clim_std(ic,0,::-1)
      poly_clim(ic,0) = gsn_add_polygon(wks,plot_TOT(ic),xp,yp,gsres)

      yp(:11) = avg_plot_NPP_clim(ic,0,:)+avg_plot_NPP_clim_std(ic,0,:)
      yp(12:) = avg_plot_NPP_clim(ic,0,::-1)-avg_plot_NPP_clim_std(ic,0,::-1)
      poly_clim(nclim+ic,0) = gsn_add_polygon(wks,plot_AVG(ic),xp,yp,gsres)

      do i=0,nthresh-1
         gsres@gsFillColor       = colors(i+1)
         yp(:11) = plot_NPP_clim(ic,i+1,:)+plot_NPP_clim_std(ic,i+1,:)
         yp(12:) = plot_NPP_clim(ic,i+1,::-1)-plot_NPP_clim_std(ic,i+1,::-1)
         poly_clim(ic,i+1) = gsn_add_polygon(wks,plot_TOT(ic),xp,yp,gsres)
         yp(:11) = avg_plot_NPP_clim(ic,i+1,:)+avg_plot_NPP_clim_std(ic,i+1,:)
         yp(12:) = avg_plot_NPP_clim(ic,i+1,::-1)-avg_plot_NPP_clim_std(ic,i+1,::-1)
         poly_clim(nclim+ic,i+1) = gsn_add_polygon(wks,plot_AVG(ic),xp,yp,gsres)
      end do
      res_clim@tiYAxisString= ""
      one_clim_plot(ic) = gsn_attach_plots(plot_TOT(ic),plot_AVG(ic),attachres1,attachres2)
   end do                                       ; end ic nclim
   delete(xp)
   delete(yp)
;---------------------------------------------------------------
; aice_clim plot with SIZ mask overlain
;---------------------------------------------------------------

  aice_cntrs=(/5,10,15,20,30,40,50, 60, 70, 80,85,90,95, 99/) ; aice

  res_aice = True
  res_aice@gsnDraw = False
  res_aice@gsnFrame = False
  res_aice@gsnPolar             = "SH"
  res_aice@gsnTickMarksOn       = False        ; Turn off longitude labels
  res_aice@cnFillPalette = "cmocean_ice"
  res_aice@cnFillOn             = True
  res_aice@cnLinesOn            = False        ; Don't draw lines between
                                            ; color contours
  res_aice@trGridType = "TriangularMesh"
  res_aice@cnFillOn = True

  res_aice@mpMaxLatF            = -52.         ; specify max lat
  res_aice@mpLandFillColor  = "grey"           ; choose color of continents.
  res_aice@mpFillDrawOrder  = "PostDraw"       ; Fill continents later to cover up lines
  res_aice@mpPerimDrawOrder  = "PostDraw"      ; Perimeter gets covered up by land
  res_aice@lbLabelFontHeightF   = 0.018

  res_aice@cnLineLabelsOn       = False              ; turn the line labels off

  res_aice@lbLabelBarOn        = False       ; Turn off labelbar
  res_aice@lbTitleOn        =  True                ; turn on title
  res_aice@lbTitleString        =  "%"
  res_aice@lbTitleOn        =  True                ; turn on title
  res_aice@lbTitlePosition  = "Bottom"              ; title position

  res_aice@cnInfoLabelOn       = False       ; Turn off informational label

  res_aice@gsnAddCyclic = True
  res_aice@gsnPolarLabelSpacing = 30.

  res_aice@gsnStringFontHeightF = 0.04
  res_aice@gsnLeftString = ""
  res_aice@gsnRightString = ""
  res_aice@gsnCenterString = ""

  res_aice@cnFillMode           = "RasterFill" ; Raster Mode

  res_aice@cnLineLabelInterval  = 0            ; More labels on lines
  res_aice@cnLevelSelectionMode = "ExplicitLevels"     ; set manual contour levels
  res_aice@cnFillColors = (/27,43,59,75,91,107,123,139,155,171,187,203,219,235,251/)                         ; cmocean_ice
  res_aice@cnLevels      =  aice_cntrs

  res_thresh = True
  res_thresh@gsnDraw          = False     ; don't draw
  res_thresh@gsnFrame         = False     ; don't advance frame
  res_thresh@cnLevelSelectionMode =  "ExplicitLevels"
  res_thresh@cnInfoLabelOn    =  False
  res_thresh@gsnLeftString    =  ""
  res_thresh@cnLevels         =  SIZ_sic
  res_thresh@tiXAxisString    = ""
  res_thresh@tiYAxisString    = ""
  res_thresh@cnLineThicknessF = 3.0       ; thicker contours
  res_thresh@cnLineLabelsOn   = False     ; no line labels
  res_thresh@trGridType = "TriangularMesh"

  res_thresh@cnLineColor = colors(0)

  res_poly = True
  res_poly = res_thresh
  res_poly@cnLevels = poly_min
  res_poly@cnLineColor = colors(1) 

  res_aice@gsnCenterString = indices(2)+") "+SIZ_season+" SIC ("+SIZ_clim_yr1+"-"+SIZ_clim_yr2+")"
  plot_SIZ_clim = gsn_csm_contour_map_polar(wks,SIZ_aice_clim,res_aice)
  SIZ_aice_clim = where((tlat.le.-70.).and.(SIZ_aice_clim.lt.SIZ_sic),(SIZ_sic+1.),SIZ_aice_clim)                              ; plotting purposes
  plot_thresh = gsn_csm_contour(wks,SIZ_aice_clim,res_thresh)
  overlay(plot_SIZ_clim,plot_thresh)

  do ic=0,nclim-1
     res_aice@gsnCenterString = indices(3+ic)+") "+poly_season+" SIC ("+clim_yr1(ic)+"-"+clim_yr2(ic)+")"
     plot_aice(ic) = gsn_csm_contour_map_polar(wks,aice_clim(ic,:,:),res_aice)
;     plot_poly_map(ic) = gsn_csm_contour(wks,poly_map(ic,:,:),res_aice)
     plot_poly_map(ic) = gsn_csm_contour(wks,poly_map(ic,:,:),res_poly)
     overlay(plot_aice(ic),plot_poly_map(ic))
  end do
;---------------------------------------------------------------
; polynya heat maps overlain on aice_clim
;---------------------------------------------------------------

;---------------------------------------------------------------
; panel plots
;---------------------------------------------------------------

  pres = True
  pres@gsnFrame = False
  pres@txFontHeightF = 0.01
  pres@txString = "CESM2-LE"
;  pres@txString = "CESM2-LE NPP~C~ ~Z85~ climatology"
  pres@gsnPanelTop = 0.78
  pres@txString = ""
  pres@gsnPanelBottom   = 0.45
  gsn_panel(wks,plot_TOT,(/1,nclim/),pres)

  pres@gsnPanelLabelBar  = True
  pres@lbTitleString = "SIC (%)"
  pres@lbTitleFontHeightF = 0.012       ; tweak the size of the labelbar title
  pres@gsnPanelTop = pres@gsnPanelBottom - 0.05
  pres@txString = ""
  pres@gsnPanelBottom   = 0.1
  gsn_panel(wks,(/plot_SIZ_clim,plot_aice(0),plot_aice(1)/),(/1,(nclim+1)/),pres)
;  gsn_panel(wks,(/plot_SIZ_clim,plot_poly_map(0),plot_poly_map(1)/),(/1,(nclim+1)/),pres)

  lgres                    = True
  lgres@lgMonoDashIndex    = True
  lgres@lgDashIndex        = 0
  lgres@lgLineColors       = colors
  labels = (/"SIZ NPP","polynya NPP"/)
  lgres@lgLineThicknessF = 2.
  lgres@lgItemType         = "Lines"        ; show lines only (default)
  lgres@lgLabelFontHeightF = .035            ; legend label font thickness
  lgres@vpWidthF           = 0.15           ; width of legend (NDC)
  lgres@vpHeightF          = 0.045           ; height of legend (NDC)
  lgres@lgPerimThicknessF  = 2.0            ; thicken the box perimeter

  lgres@lgPerimOn = False            ; turn off perimeter

  nitems = dimsizes(labels)                 ; number of legend items

  xleg = 0.83
  yleg = 0.68
  gsn_legend_ndc(wks,nitems,labels,xleg,yleg,lgres)

  labels_pa = (/"Sea Ice Zone ("+SIZ_clim_yr1+"-"+SIZ_clim_yr2+" "+SIZ_sic+"% SIC)","polynyas"/)
  lgres@lgLabelFontHeightF = .035            ; legend label font thickness
  lgres@vpWidthF           = 0.2           ; width of legend (NDC)
  lgres@vpHeightF          = 0.035           ; height of legend (NDC)
;  delete(lgres@lgLineColors)
;  lgres@lgLineColors       = colors_poly

  xleg = 0.38
  yleg = 0.08
  gsn_legend_ndc(wks,2,labels_pa,xleg,yleg,lgres)

  frame(wks)

end
