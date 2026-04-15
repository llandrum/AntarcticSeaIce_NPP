; Figure 4 for GRL paper.
; Plots mean NPP for user defined season(s) and base period, and changes
; in NPP for user-defined end period.
; October  2025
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

  s2d = 60.*60.*24.
  cm2m = 100.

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
  fNPP = datadir+"photoC_TOT_zint/"+CESM2_case_short+"."+nCESM2+"sim."+NPP_season+"_photoC_TOT_zint."+nyr_stats+"yr_stats."+CESM2_yr1+"-"+CESM2_yr2+".nc"
  fSIZ = datadir+"aice/stats/"+CESM2_case_short+"."+nCESM2+"sim."+SIZ_season+"_aice."+nyr_SIZ+"yr_stats."+SIZ_yr1+"-"+SIZ_yr2+".nc"

  if (nclim.eq.1) then
     psout = get_script_prefix_name()+"."+clim_yr1(0)+"-"+clim_yr2(0)
  else
     psout = get_script_prefix_name()+"."+nclim+"_clim"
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
  clim_NPP = new((/nclim,nseason,nj,ni/),float)

  do i=0,nclim-1
     y1 = clim_yr1(i) - CESM2_yr1
     do is=0,nseason-1
        f1 = addfile(faice(is),"r")
        clim_aice(i,is,:,:) = f1->stats(y1,0,:shj-1,:)
        f3 = addfile(fNPP(is),"r")
        clim_NPP(i,is,:,:) = f3->stats(y1,0,:shj-1,:)
     end do
  end do
  f4 = addfile(fSIZ,"r")
  clim_SIZ = f4->stats(0,0,:shj-1,:)
  if (max(clim_SIZ).lt.1.1) then
     clim_SIZ = 100.*clim_SIZ
  end if

  mask_SIZ = where(clim_SIZ.lt.SIZ_SIC,clim_SIZ@_FillValue,1.)
  mask_SIZ = where((tlat.lt.-70).and.(.not.ismissing(clim_SIZ)),1.,mask_SIZ)
  mask_SIZ4d = conform(clim_NPP,mask_SIZ,(/2,3/))
  clim_NPP = mask_SIZ4d*clim_NPP

  clim_NPP = s2d/cm2m*clim_NPP				; mmolC/m3 cm/s to mmolC/m2/day
  NPP_units = "mmol C m~S~-2~N~ day~S~-1~N~"
  if (max(clim_aice).lt.1.1) then
     clim_aice = 100.*clim_aice
  end if 

  diff_clim_NPP = clim_NPP(1:,:,:,:)
  do i=0,nclim-2
     diff_clim_NPP(i,:,:,:) = clim_NPP(nclim+i-1,:,:,:) - clim_NPP(0,:,:,:)
  end do

  clim_aice!0 = "year"
  clim_aice!1 = "season"
  clim_aice@lat2d = tlat
  clim_aice@lon2d = tlon
  clim_NPP@lat2d = tlat
  clim_NPP@lon2d = tlon
 
  diff_clim_NPP@lat2d = tlat
  diff_clim_NPP@lon2d = tlon

;************************************************
; resource list for contours
;************************************************
  wks  = gsn_open_wks("pdf",psout)             ; open a ps file

  plot_NPP = new(nclim*nseason,graphic)
  plot_over= new(2*nclim*nseason,graphic)

  plot_diff_NPP = new((nclim-1)*nseason,graphic)
  plot_over_diff = new(2*nclim*nseason,graphic)

  NPP_cntrs= (/1.,5.,10.,25.,30.,35.,40.,45.,50.,55.,60.,65.,70.,75./) ; NPP
  NPP_FillColors = (/4,21,38,55,72,89,106,123,140,157,174,191,208,225,244/)                         ; cmocean_ice

  res_NPP = True
  res_NPP@gsnDraw = False
  res_NPP@gsnFrame = False
  res_NPP@gsnPolar             = "SH"
  res_NPP@gsnTickMarksOn       = False        ; Turn off longitude labels
  res_NPP@cnFillPalette = "cmocean_algae"
  res_NPP@cnFillOn             = True
  res_NPP@cnLinesOn            = False        ; Don't draw lines between
   
  res_NPP@lbLabelAutoStride    = True                 ; control labelbar labels
  res_NPP@cnLineLabelsOn       = False              ; turn the line labels off
                                         ; color contours
  res_NPP@trGridType = "TriangularMesh"

  res_NPP@mpMaxLatF            = -52.         ; specify max lat
  res_NPP@mpLandFillColor  = "grey"           ; choose color of continents.
  res_NPP@mpFillDrawOrder  = "PostDraw"       ; Fill continents later to cover up lines
  res_NPP@mpPerimDrawOrder  = "PostDraw"      ; Perimeter gets covered up by land
  res_NPP@lbLabelFontHeightF   = 0.02
  res_NPP@gsnStringFont = "helvetica-bold"                  ; set gsnLeft/Center/RightString font

  res_NPP@lbLabelBarOn        = True       ; Turn off labelbar
  res_NPP@lbTitleOn        =  False                ; turn on title
  res_NPP@lbTitlePosition  = "Bottom"              ; title position

  res_NPP@cnInfoLabelOn       = False       ; Turn off informational label

  res_NPP@gsnAddCyclic = True
  res_NPP@gsnPolarLabelSpacing = 30.

  res_NPP@gsnStringFontHeightF = 0.02
  res_NPP@gsnLeftString = ""
  res_NPP@gsnRightString = ""
  res_NPP@gsnCenterString = ""
  res_NPP@gsnStringFontHeightF = 0.02
  res_NPP@lbLabelBarOn  = False

  res_NPP@cnFillMode           = "RasterFill" ; Raster Mode
;  res_NPP@gsnSpreadColors      = True                 ; use full colormap

  res_diff = True
  res_diff = res_NPP
  res_diff@cnFillPalette = "BlWhRe"
  res_diff@cnLevelSelectionMode = "ManualLevels"     ; set manual contour levels
  res_diff@cnMaxLevelValF       = 50.
  res_diff@cnMinLevelValF       = -50.
  res_diff@cnLevelSpacingF      = 5.

  res_NPP@cnLevelSelectionMode = "ExplicitLevels"     ; set manual contour levels
  res_NPP@cnLevels      =  NPP_cntrs
  res_NPP@cnFillColors = NPP_FillColors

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

  res_NPP@gsnCenterString = ""
  res_NPP@gsnRightString = ""
  res_NPP@gsnLeftString = ""

  clim_aice@units = ""					; prevent gsn_csm_contour from adding units to figure
  indices = (/"a","b","c","d","e","f","g","h","i"/) + ")"
  do ic=0,nclim-1
     res_NPP@gsnRightString = ""
     do is=0,nseason-1
        res_NPP@gsnLeftString = indices(4*ic+is)+" "+NPP_season(is)
        if (is.eq.nseason-1) then
            res_NPP@gsnLeftString = ""
            res_NPP@gsnRightString = indices(4*ic+is)+" "+NPP_season(is)
        end if
        if (ic.eq.1) then
           if (is.eq.nseason-1) then
              res_diff@gsnLeftString = ""
              res_diff@gsnRightString = indices(4*ic+is)+" "+NPP_season(is)
           else
              res_diff@gsnRightString = ""
              res_diff@gsnLeftString = indices(4*ic+is)+" "+NPP_season(is)
           end if
           plot_diff_NPP((ic-1)*nseason+is) = gsn_csm_contour_map_polar(wks,diff_clim_NPP(ic-1,is,:,:),res_diff)
        end if
        plot_NPP(ic*nseason+is) = gsn_csm_contour_map_polar(wks,clim_NPP(ic,is,:,:),res_NPP)
        if (overlay_SIC) then
           if (ic.eq.0) then
              resC@cnLevels         =  SIC_C
              resC@cnLineColor =  "black"
           else
              resC@cnLevels         =  SIC_C2
              resC@cnLineColor =  "white"
           end if
           plot_over(ic*nseason+is) = gsn_csm_contour(wks,clim_aice(ic,is,:,:),resC)
           overlay(plot_NPP(ic*nseason+is),plot_over(ic*nseason+is))

           plot_over_diff(ic*nseason+is) = gsn_csm_contour(wks,clim_aice(ic,is,:,:),resC)
           plot_over_diff(ic*nseason+is+1) = gsn_csm_contour(wks,clim_aice(ic,is,:,:),resC)
           if (ic.gt.0) then
              overlay(plot_diff_NPP(is),plot_over_diff(is))
              overlay(plot_diff_NPP(is),plot_over_diff(ic*nseason+is))
           end if
        end if
        res_NPP@gsnLeftString = ""
     end do
  end do

   pres = True
   pres@gsnFrame = False
   pres@txFontHeightF = 0.02
   pres@gsnPanelLabelBar  = False
   pres@lbLabelAutoStride = True
   pres@gsnMaximize     = True                 ; fill up the page

   title_text = " CESM2-LE NPP"
   pres@txString = title_text
   pres@gsnPanelLabelBar  = True
   pres@lbTitleString = NPP_units
   pres@lbTitleFontHeightF = 0.012       ; tweak the size of the labelbar title
   pres@lbBoxEndCapStyle = "TriangleHighEnd"

   if (plot_type.eq."mean") then
      gsn_panel(wks,plot_NPP,(/nclim,nseason/),pres)
   else
      pres@gsnPanelBottom   = 0.55
      gsn_panel(wks,plot_NPP(:nseason-1),(/1,nseason/),pres)
      pres@gsnPanelTop = pres@gsnPanelBottom - 0.06
      pres@txString = "      Change in NPP ~C~ ~Z75~(("+clim_yr2(1)+"-"+clim_yr1(1)+") - ("+clim_yr2(0)+"-"+clim_yr1(0)+"))"
      pres@gsnPanelBottom   = 0.08
      pres@lbBoxEndCapStyle = "TriangleBothEnds"

      gsn_panel(wks,plot_diff_NPP,(/(nclim-1),nseason/),pres)
   end if

   frame(wks)

end
