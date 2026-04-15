; Figure 2 for GRL paper.
; climatological top 150m general N and light limitations
; September 2025
;
; modified for light limitation
; March 2025
;
; modified for plotting mean in base year and difference
; for aice, hi, NPP for user specified seasons and time periods.
; Assumes netCDF files of statistics have already been created.
; NOTE: currently only for SH.
; February 2025
;
;modified to plot base climatology and differences from that
; for user-specified month and years.
; Assumes statistics for years have already been computed....
;
; LLandrum
; Feb, 2023
;----------------------------------------------------------------------------------
load "$NCARG_ROOT/lib/ncarg/nclscripts/csm/gsn_code.ncl"
load "$NCARG_ROOT/lib/ncarg/nclscripts/csm/gsn_csm.ncl"
load "$NCARG_ROOT/lib/ncarg/nclscripts/csm/contributed.ncl"
load "$NCARG_ROOT/lib/ncarg/nclscripts/csm/shea_util.ncl"

begin
; ==============================================================
; User defined parameters that specify region of globe to consider
; ==============================================================
  plot_type = "diff"			; mean to plot means or diff to plot mean of first climatology and differences thereafter
  plot_nutrient_lim = True
  nutrient2plot = "Fe"
  type2plot = "general"			; diat, sp or general (diat + sp)
  if (type2plot.eq."general") then
     var_name = "diatC_spC_zint_150m_"+nutrient2plot+"_lim"
  else
     var_name = type2plot+"_"+nutrient2plot+"_lim_surf"  
  end if

  CESM2_case_short = "CESM2-LE"
  nCESM2 = 50

  CESM2_yr1 = 1850
  CESM2_yr2 = 2100

  hem = "SH"
  if (hem.ne."SH") then
     print("only SH working now")
     return
  end if

  overlay_SIC = True					; True to overlay sea ice concentration contour line
  SIC_C = 15.						; SIC value to contour in %
  SIC_C2 = 15.

  NPP_season = (/"OND","JFM"/)
  ice_season = NPP_season
  nseason = dimsizes(NPP_season)

  nyr_stats = 10                                        ; number of years over which statistics have been generated
  clim_yr1 = (/2000,(2100-nyr_stats)/)
  clim_yr2 = clim_yr1 + nyr_stats - 1
  nclim = dimsizes(clim_yr1)

  datadir = "your_data_directory/"

  month_names = (/"JAN","FEB","MAR","APR","MAY","JUN","JUL","AUG","SEP","OCT","NOV","DEC"/)

  SIZ_season = "JJA"
  nyr_SIZ = 30
  SIZ_yr1 = 1920
  SIZ_yr2 = SIZ_yr1 + nyr_SIZ -1
  SIZ_SIC = 15.

  faice = datadir+"aice/stats/"+CESM2_case_short+"."+nCESM2+"sim."+ice_season+"_aice."+nyr_stats+"yr_stats."+CESM2_yr1+"-"+CESM2_yr2+".nc"
  fLightLim = datadir+"light_limit/"+CESM2_case_short+"."+nCESM2+"sim."+NPP_season+"_diatC_spC_zint_150m_light_lim."+nyr_stats+"yr_stats."+CESM2_yr1+"-"+CESM2_yr2+".nc"
  fNLim = datadir+nutrient2plot+"_limit/"+CESM2_case_short+"."+nCESM2+"sim."+NPP_season+"_"+var_name+"."+nyr_stats+"yr_stats."+CESM2_yr1+"-"+CESM2_yr2+".nc"
  fSIZ = datadir+"aice/stats/"+CESM2_case_short+"."+nCESM2+"sim."+SIZ_season+"_aice."+nyr_SIZ+"yr_stats."+SIZ_yr1+"-"+SIZ_yr2+".nc"

  if (nclim.eq.1) then
     psout = get_script_prefix_name()+"."+clim_yr1(0)+"-"+clim_yr2(0)
  else
     psout = get_script_prefix_name()+"."+nclim+"_clim"
  end if
  if (plot_nutrient_lim) then
     psout = psout+"."+type2plot+"_"+nutrient2plot+"_lim"
  end if
  psout = psout + "."+plot_type
; ==============================================================
;-------------------------------------------------------------------------------
  f1 = addfile(faice(0),"r")
  tmplat = f1->TLAT
  shj = max(ind(tmplat(:,0).le.-40.))
  delete(tmplat)
  tlat = f1->TLAT(:shj-1,:)
  tlon = f1->TLON(:shj-1,:)
  dims = dimsizes(tlat)
  nj = dims(0)
  ni = dims(1)

  clim_aice = new((/nclim,nseason,nj,ni/),float)
  clim_LightLim = new((/nclim,nseason,nj,ni/),float)
  clim_NLim = new((/nclim,nseason,nj,ni/),float)

  do i=0,nclim-1
     y1 = clim_yr1(i) - CESM2_yr1
     do is=0,nseason-1
        f1 = addfile(faice(is),"r")
        clim_aice(i,is,:,:) = f1->stats(y1,0,:shj-1,:)
        f3 = addfile(fLightLim(is),"r")
        clim_LightLim(i,is,:,:) = f3->stats(y1,0,:shj-1,:)
        f4 = addfile(fNLim(is),"r")
        clim_NLim(i,is,:,:) = f4->stats(y1,0,:shj-1,:)
     end do
  end do
  f4 = addfile(fSIZ,"r")
  clim_SIZ = f4->stats(0,0,:shj-1,:)
  if (max(clim_SIZ).lt.1.1) then
     clim_SIZ = 100.*clim_SIZ
  end if

  mask_SIZ = where(clim_SIZ.lt.SIZ_SIC,clim_SIZ@_FillValue,1.)
  mask_SIZ = where((tlat.lt.-70).and.(.not.ismissing(clim_SIZ)),1.,mask_SIZ)
  mask_SIZ4d = conform(clim_LightLim,mask_SIZ,(/2,3/))
  clim_LightLim = mask_SIZ4d*clim_LightLim
  clim_NLim = mask_SIZ4d*clim_NLim

  if (max(clim_aice).lt.1.1) then
     clim_aice = 100.*clim_aice
  end if 

  diff_clim_Light = clim_LightLim(1:,:,:,:)
  diff_clim_Nut = clim_NLim(1:,:,:,:)
  do i=0,nclim-2
     diff_clim_Light(i,:,:,:) = clim_LightLim(nclim+i-1,:,:,:) - clim_LightLim(0,:,:,:)
     diff_clim_Nut(i,:,:,:) = clim_NLim(nclim+i-1,:,:,:) - clim_NLim(0,:,:,:)
  end do


  clim_aice!0 = "year"
  clim_aice!1 = "season"
  clim_aice@lat2d = tlat
  clim_aice@lon2d = tlon
  clim_LightLim@lat2d = tlat
  clim_LightLim@lon2d = tlon
  clim_NLim@lat2d = tlat
  clim_NLim@lon2d = tlon
 
  diff_clim_Light@lat2d = tlat
  diff_clim_Light@lon2d = tlon
  diff_clim_Nut@lat2d = tlat
  diff_clim_Nut@lon2d = tlon

;************************************************
; resource list for contours
;************************************************
  wks  = gsn_open_wks("pdf",psout)             ; open a ps file

  plot_Lim = new(2*nclim*nseason,graphic)
  plot_LightLim = new(nclim*nseason,graphic)
  plot_over= new(3*nclim*nseason,graphic)

  plot_diff_LightLim = new((nclim-1)*nseason,graphic)
  plot_diff_Lim = new(2*(nclim-1)*nseason,graphic)
  plot_over_diff = new(3*nclim*nseason,graphic)

  cmap = RGBtoCmap("/glade/u/home/landrum/mydiags/ice_diag_swift/rgb/julies.rgb")
  n_colors_one = 16
  n_colors_two = 101
  SIC_cntrs= 1.*(/5,10,15,20,30,40,50, 60, 70, 80,85,90,95, 99/) ; aice
  SIT_cntrs= (/0.05,0.1,0.15,0.2,0.25,0.3,0.35,0.4,0.45,0.5,0.6,0.7,0.8,1.0/) ; hi
  LL_cntrs = 0.01*SIC_cntrs					; light limitation 0-1
;  LL_cntrs = 0.02*SIC_cntrs
;  LL_cntrs= (/0.98,0.981,0.9815,0.982,0.9825,0.983,0.9835,0.984,0.9845,0.985,0.9855,0.987,0.988,1.0/) ; hi

  LL_FillColors = (/13,21,30,37,46,53,61,70,77,85,93,101,110,118,127/)                         ; cmocean_ice

  res_LL = True
  res_LL@gsnDraw = False
  res_LL@gsnFrame = False
  res_LL@gsnPolar             = "SH"
  res_LL@gsnTickMarksOn       = False        ; Turn off longitude labels
  res_LL@cnFillPalette = "cmocean_ice"
  res_LL@cnFillOn             = True
  res_LL@cnLinesOn            = False        ; Don't draw lines between
   
  res_LL@lbLabelAutoStride    = True                 ; control labelbar labels
  res_LL@cnLineLabelsOn       = False              ; turn the line labels off
                                         ; color contours
  res_LL@trGridType = "TriangularMesh"

  res_LL@mpMaxLatF            = -52.         ; specify max lat
  res_LL@mpLandFillColor  = "grey"           ; choose color of continents.
  res_LL@mpFillDrawOrder  = "PostDraw"       ; Fill continents later to cover up lines
  res_LL@mpPerimDrawOrder  = "PostDraw"      ; Perimeter gets covered up by land
  res_LL@lbLabelFontHeightF   = 0.02
  res_LL@gsnStringFont = "helvetica-bold"                  ; set gsnLeft/Center/RightString font

  res_LL@lbLabelBarOn        = True       ; Turn off labelbar
  res_LL@lbTitleOn        =  False                ; turn on title
  res_LL@lbTitlePosition  = "Bottom"              ; title position

  res_LL@cnInfoLabelOn       = False       ; Turn off informational label

  res_LL@gsnAddCyclic = True
  res_LL@gsnPolarLabelSpacing = 30.

  res_LL@gsnStringFontHeightF = 0.02
  res_LL@gsnLeftString = ""
  res_LL@gsnRightString = ""
  res_LL@gsnCenterString = ""
  res_LL@gsnStringFontHeightF = 0.02
  res_LL@lbLabelBarOn  = False

  res_LL@cnFillMode           = "RasterFill" ; Raster Mode
;  res_LL@gsnSpreadColors      = True                 ; use full colormap

  res_diff = True
  res_diff = res_LL
  res_diff@cnFillPalette = "BlWhRe"
  res_diff@cnLevelSelectionMode = "ManualLevels"     ; set manual contour levels
  res_diff@cnMaxLevelValF       = 0.5
  res_diff@cnMinLevelValF       = -0.5
  res_diff@cnLevelSpacingF      = 0.05

  res_LL@cnLineLabelInterval  = 0            ; More labels on lines
  res_LL@cnLevelSelectionMode = "ExplicitLevels"     ; set manual contour levels
  res_LL@cnLevels      =  LL_cntrs
;  res_LL@cnFillPalette = "NEO_div_vegetation_b"
  res_LL@cnFillPalette = "MPL_PRGn"
  res_LL@cnFillColors = LL_FillColors

  resC = True
  resC@gsnDraw          = False     ; don't draw
  resC@gsnFrame         = False     ; don't advance frame
  resC@cnLevelSelectionMode =  "ExplicitLevels"
  resC@cnInfoLabelOn    =  False
  resC@gsnLeftString    =  ""
  resC@cnLevels         =  SIC_C
  resC@tiXAxisString    = ""
  resC@tiYAxisString    = ""
  resC@cnLineThicknessF = 2.0       ; thicker contours
  resC@cnLineLabelsOn   = False     ; no line labels
  resC@trGridType = "TriangularMesh"

  restmp = True
  restmp = resC

  res_LL@gsnCenterString = ""
  res_LL@gsnRightString = ""
  res_LL@gsnLeftString = ""

  clim_aice@units = ""					; prevent gsn_csm_contour from adding units to figure
  indices = (/"a","b","c","d","e","f","g","h","i"/) + ")"
  do ic=0,nclim-1
     do is=0,nseason-1
        res_LL@gsnCenterString = indices(4*ic+is)+" "+NPP_season(is)+" Light"

        if (ic.eq.1) then
           res_diff@gsnCenterString = indices(4*ic+is)+" "+NPP_season(is)+" Light"
           plot_diff_LightLim((ic-1)*nseason+is) = gsn_csm_contour_map_polar(wks,diff_clim_Light(ic-1,is,:,:),res_diff)
           plot_diff_Lim((ic-1)*2*nseason+is) = gsn_csm_contour_map_polar(wks,diff_clim_Light(ic-1,is,:,:),res_diff)
           res_diff@gsnCenterString = indices(4*ic+2+is)+" "+NPP_season(is)+" "+nutrient2plot
           plot_diff_Lim((ic-1)*2*nseason+is+2) = gsn_csm_contour_map_polar(wks,diff_clim_Nut(ic-1,is,:,:),res_diff)
        end if
        plot_LightLim(ic*nseason+is) = gsn_csm_contour_map_polar(wks,clim_LightLim(ic,is,:,:),res_LL)
        plot_Lim(ic*2*nseason+is) = gsn_csm_contour_map_polar(wks,clim_LightLim(ic,is,:,:),res_LL)
        if (ic.eq.0) then
           res_LL@gsnCenterString = indices(4*ic+nseason+is)+" "+NPP_season(is)+" "+nutrient2plot
        end if 
        plot_Lim(ic*2*nseason+is+2) = gsn_csm_contour_map_polar(wks,clim_NLim(ic,is,:,:),res_LL)
        if (overlay_SIC) then
           if (ic.eq.0) then
              resC@cnLevels         =  SIC_C
;              resC@cnLineDashPattern =  0
              resC@cnLineColor =  "black"
           else
              resC@cnLevels         =  SIC_C2
;              resC@cnLineDashPattern =  1
              resC@cnLineColor =  "white"
           end if
           plot_over(ic*3*nseason+is) = gsn_csm_contour(wks,clim_aice(ic,is,:,:),resC)
           overlay(plot_Lim(ic*2*nseason+is),plot_over(ic*3*nseason+is))
           plot_over(ic*3*nseason+is+1) = gsn_csm_contour(wks,clim_aice(ic,is,:,:),resC)
           overlay(plot_Lim(ic*2*nseason+is+2),plot_over(ic*3*nseason+is+1))
           plot_over(ic*3*nseason+is+2) = gsn_csm_contour(wks,clim_aice(ic,is,:,:),resC)
           overlay(plot_LightLim(ic*nseason+is),plot_over(ic*3*nseason+is+2))

           plot_over_diff(ic*3*nseason+3*is) = gsn_csm_contour(wks,clim_aice(ic,is,:,:),resC)
           plot_over_diff(ic*3*nseason+3*is+1) = gsn_csm_contour(wks,clim_aice(ic,is,:,:),resC)
           plot_over_diff(ic*3*nseason+3*is+2) = gsn_csm_contour(wks,clim_aice(ic,is,:,:),resC)
           if (ic.gt.0) then
              overlay(plot_diff_Lim(is),plot_over_diff(3*is))
              overlay(plot_diff_Lim(is+2),plot_over_diff(3*is+1))
              overlay(plot_diff_LightLim(is),plot_over_diff(3*is+2))

              overlay(plot_diff_Lim(is),plot_over_diff(ic*3*nseason+3*is))
              overlay(plot_diff_Lim(is+2),plot_over_diff(ic*3*nseason+3*is+1))
              overlay(plot_diff_LightLim(is),plot_over_diff(ic*3*nseason+3*is+2))
           end if
        end if
        res_LL@gsnLeftString = ""
     end do
  end do

   pres = True
   pres@gsnFrame = False
   pres@txFontHeightF = 0.02
   pres@gsnPanelLabelBar  = False
   pres@lbLabelAutoStride = True
   pres@gsnMaximize     = True                 ; fill up the page

   title_text = " CESM2-LE Light Limitation within JJA SIZ"
;   pres@txString = title_text
   if (type2plot.eq."general") then
      pres@txString = "Light & "+nutrient2plot+" Limitation ~Z85~ ~C~        ("+clim_yr1(0)+"-"+clim_yr2(0)+")"

   else
      pres@txString = "Light & "+type2plot+" "+nutrient2plot+" Limitation ("+clim_yr1(0)+"-"+clim_yr2(0)+")"
   end if
   pres@gsnPanelLabelBar  = True

;   pres@gsnPanelRight = 0.58

   if (plot_nutrient_lim) then
      if (plot_type.eq."mean") then
         gsn_panel(wks,plot_Lim,(/nclim,2*nseason/),pres)
      else
         pres@gsnPanelBottom   = 0.5
         gsn_panel(wks,plot_Lim(:2*nseason-1),(/1,2*nseason/),pres)
         pres@gsnPanelTop = pres@gsnPanelBottom 
         pres@gsnPanelBottom   = 0.08
         pres@lbBoxEndCapStyle = "TriangleBothEnds"

         pres@txString = "Changes in Light & "+nutrient2plot+" Limitation ~Z85~ ~C~     (("+clim_yr1(1)+"-"+clim_yr2(1)+") - ("+clim_yr1(0)+"-"+clim_yr2(0)+"))"
         gsn_panel(wks,plot_diff_Lim,(/(nclim-1),2*nseason/),pres)
      end if
   else
      pres@txString = "Light Limitation"
      if (plot_type.eq."mean") then
         gsn_panel(wks,plot_LightLim,(/nclim,nseason/),pres)
      else
         pres@gsnPanelBottom   = 0.55
         gsn_panel(wks,plot_LightLim(:nseason-1),(/1,nseason/),pres)
         pres@gsnPanelTop = pres@gsnPanelBottom - 0.04
         pres@gsnPanelBottom   = 0.1
         gsn_panel(wks,plot_diff_LightLim,(/(nclim-1),nseason/),pres)
      end if
   end if

   frame(wks)

end
