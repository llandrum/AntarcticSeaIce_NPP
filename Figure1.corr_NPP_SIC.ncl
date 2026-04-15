; Figure 1 for GRL submission
; plots correlation coefficients for user-specified climates between
; SIC & NPP (for user-specified seasons).
;
; LLandrum
; September, 2025
;----------------------------------------------------------------------------------
load "$NCARG_ROOT/lib/ncarg/nclscripts/csm/gsn_code.ncl"
load "$NCARG_ROOT/lib/ncarg/nclscripts/csm/gsn_csm.ncl"
load "$NCARG_ROOT/lib/ncarg/nclscripts/csm/contributed.ncl"
load "$NCARG_ROOT/lib/ncarg/nclscripts/csm/shea_util.ncl"

begin
; ==============================================================
; User defined parameters that specify region of globe to consider
; ==============================================================
  CESM2_case_short = "CESM2-LE"
  nCESM2 = 50

  corr_yr1 = (/2000,2090/)
  nyr_corr = 10
  corr_yr2 = corr_yr1 + nyr_corr - 1

  ncorr = dimsizes(corr_yr1)

  hem = "SH"
  if (hem.ne."SH") then
     print("only SH working now")
     return
  end if

  overlay_SIC = True					; True to overlay 15% and 85% SIC
  overlay_summer_SIC = True				; True to overlay 15% and 85% SIC for summer season

  ice_season = "OND"
  NPP_season = (/"OND","JFM"/)
  nNPP_season = dimsizes(NPP_season)

  nyr_stats = 20                                        ; number of years over which statistics have been generated
  CESM2_yr1 = 1850
  CESM2_yr2 = 2100
  nyr_CESM2 = CESM2_yr2 - CESM2_yr1 + 1
  clim_yr1 = (/2001,(2100-nyr_stats+1)/)
  clim_yr2 = clim_yr1 + nyr_stats - 1
  nclim = dimsizes(clim_yr1)

  datadir = "your_data_directory/"

  month_names = (/"JAN","FEB","MAR","APR","MAY","JUN","JUL","AUG","SEP","OCT","NOV","DEC"/)

  mask_SIZ = True                               ; True to plot only for SIZ
  SIZ_season = "JJA"
;  nyr_SIZ = 30
;  SIZ_yr1 = 1920
  nyr_SIZ = 42
  SIZ_yr1 = 1979
  SIZ_yr2 = SIZ_yr1 + nyr_SIZ -1
  SIZ_SIC = 15.

  faice = datadir+"aice/stats/"+CESM2_case_short+"."+nCESM2+"sim."+ice_season+"_aice."+nyr_stats+"yr_stats."+CESM2_yr1+"-"+CESM2_yr2+".nc"
  faiceJFM = datadir+"aice/stats/"+CESM2_case_short+"."+nCESM2+"sim.JFM_aice."+nyr_stats+"yr_stats."+CESM2_yr1+"-"+CESM2_yr2+".nc"

;  fNPP = datadir+"photoC_TOT_zint/"+CESM2_case_short+"."+nCESM2+"sim."+NPP_season+"_photoC_TOT_zint."+nyr_stats+"yr_stats."+CESM2_yr1+"-"+CESM2_yr2+".nc"
  fSIZ = datadir+"aice/stats/"+CESM2_case_short+"."+nCESM2+"sim."+SIZ_season+"_aice."+nyr_SIZ+"yr_stats."+SIZ_yr1+"-"+SIZ_yr2+".nc"

  pr99 = 0.95                  ;; significance level if plotting only significant values
  plot_signif = True            ; True to plot only values that exceed pr99*100% significance, false otherwise

  if (ncorr.eq.1) then
     psout = get_script_prefix_name()+"."+corr_yr1
  else
     psout = get_script_prefix_name()+"."+ncorr+"_nyrs"
  end if
  if (mask_SIZ) then
     psout = psout+"."+SIZ_yr1+"-"+SIZ_yr2+"."+SIZ_season+"_SIZ"
  end if

; ==============================================================
;-----------------------------------------------------------------------------------------
; calculate significance
;-----------------------------------------------------------------------------------------
   ntot = nyr_corr*nCESM2
   dof = ntot - 1

   pr1 = 1.- 0.5*(1.-pr99)              ;; one-sided probability

   stdt = cdft_t(pr1,dof)               ;; t-value for given one-sided probability
   signif = stdt/sqrt(stdt^2 + (dof-2))
   print(100.*pr99+"% Significance = "+signif)
;-------------------------------------------------------------------------------
  do ic=0,ncorr-1
     if (corr_yr1(ic).ne.corr_yr2(ic)) then
        fRaice = datadir+"CESM2-LE."+nCESM2+"sim."+hem+"."+ice_season+"_aice."+NPP_season+"_NPP.corr."+corr_yr1(ic)+"-"+corr_yr2(ic)+".nc"
     else
        fRaice = datadir+"CESM2-LE."+nCESM2+"sim."+hem+"."+ice_season+"_aice."+NPP_season+"_NPP.corr."+corr_yr1(ic)+".nc"
     end if
     do i=0,nNPP_season-1
        f1 = addfile(fRaice(i),"r")
        if ((ic.eq.0).and.(i.eq.0)) then
           tlat = f1->TLAT
           tlon = f1->TLON
           dims = dimsizes(tlat)
           nj = dims(0)
           ni = dims(1)
           Raice = new((/ncorr,nNPP_season,nj,ni/),float)
        end if
        Raice(ic,i,:,:) = f1->r
     end do
  end do
;-----------------------------------------------------------------------------------------
; get SIC if overlays...
;-----------------------------------------------------------------------------------------
   if (overlay_SIC) then
      f2 = addfile(faice,"r")
      aice = f2->stats(:ncorr-1,0,:nj-1,:)				; metadata

      do ic=0,ncorr-1
         iy = corr_yr1(ic) - CESM2_yr1
         if (iy.ge.(nyr_CESM2-nyr_stats)) then                        ; oops....correlations for one year and longer aice climatology
            iy = nyr_CESM2-nyr_stats
         end if

         aice(ic,:,:) = f2->stats(iy,0,:nj-1,:)
      end do
      if (max(aice).lt.1.1) then
         aice = 100.*aice
      end if
      aice@lat2d = tlat
      aice@lon2d = tlon
   end if

   if (overlay_summer_SIC) then
      f2 = addfile(faiceJFM,"r")
      aice_JFM = f2->stats(:ncorr-1,0,:nj-1,:) 				; metadata
      do ic=0,ncorr-1
         iy = corr_yr1(ic) - CESM2_yr1
         if (iy.lt.(nyr_CESM2-nyr_stats)) then
            aice_JFM(ic,:,:) = f2->stats(iy+1,0,:nj-1,:)				; need for following summer
         else
            ii = nyr_CESM2-nyr_stats
            aice_JFM(ic,:,:) = f2->stats(ii,0,:nj-1,:)                              ; need for following summer
         end if
      end do
      if (max(aice_JFM).lt.1.1) then
         aice_JFM = 100.*aice_JFM
      end if
      aice_JFM@lat2d = tlat
      aice_JFM@lon2d = tlon
   end if

;-----------------------------------------------------------------------------------------
; create SIZ mask if appropriate
;-----------------------------------------------------------------------------------------

   if (mask_SIZ) then
      f4 = addfile(fSIZ,"r")
      clim_SIZ = f4->stats(0,0,:nj-1,:)
      if (max(clim_SIZ).lt.1.1) then
         clim_SIZ = 100.*clim_SIZ
      end if

      SIZ_mask = where(clim_SIZ.lt.SIZ_SIC,clim_SIZ@_FillValue,1.)
      SIZ_mask = where((tlat.lt.-70).and.(.not.ismissing(clim_SIZ)),1.,SIZ_mask)
      SIZ4d_mask = conform(Raice,SIZ_mask,(/2,3/))

      Raice = SIZ4d_mask*Raice

      SIZ3d_mask = conform(aice,SIZ_mask,(/1,2/))
      aice = SIZ3d_mask*aice
   end if
;-----------------------------------------------------------------------------------------------

  Raice@lat2d = tlat
  Raice@lon2d = tlon

;************************************************
; resource list for contours
;************************************************
  wks  = gsn_open_wks("pdf",psout)             ; open a ps file

  plot = new(ncorr*nNPP_season,graphic)
  plot2 = new(ncorr*nNPP_season,graphic)
  plot_aice = new(ncorr*nNPP_season,graphic)
  plot_JFM = new(ncorr*nNPP_season,graphic)

  SIC_cntrs= 1.*(/5,10,15,20,30,40,50, 60, 70, 80,85,90,95, 99/) ; aice
  NPP_cntrs= (/0.001,0.005,0.009,0.013,0.017,0.021,0.025,0.029,0.033,0.037,0.041,0.045,0.049,0.053/) ; NPP

  res = True
  res@gsnDraw = False
  res@gsnFrame = False
  res@gsnTickMarksOn       = False        ; Turn off longitude labels
  res@cnFillOn             = True
  res@cnLinesOn            = False        ; Don't draw lines between
   
  res@lbLabelAutoStride    = True                 ; control labelbar labels
  res@cnLineLabelsOn       = False              ; turn the line labels off
                                         ; color contours
  res@trGridType = "TriangularMesh"
  res@cnFillOn = True

  res@lbLabelFontHeightF   = 0.01

  res@lbLabelBarOn        = False       ; Turn off labelbar
  res@lbTitleOn        =  False                ; turn on title

  res@cnInfoLabelOn       = False       ; Turn off informational label

  res@gsnAddCyclic = True

  res@gsnStringFontHeightF = 0.02
  res@gsnLeftString = ""
  res@gsnRightString = ""
  res@gsnCenterString = ""

  res@cnFillMode           = "RasterFill" ; Raster Mode

  res@cnFillPalette = "cmocean_balance"
  res@cnLevelSelectionMode = "ManualLevels"     ; set manual contour levels
  res@cnMaxLevelValF       = 1.
  res@cnMinLevelValF       = -1.
  res@cnLevelSpacingF      = .05

  res2 = True
  res2@trGridType = "TriangularMesh"
  res2@cnMonoFillScale = True
  res2@cnFillScaleF = 0.5
  res2@cnLinesOn            = False                ; turn off contour lines
  res2@cnLineLabelsOn       = False              ; turn the line labels off
  res2@cnInfoLabelOn       = False       ; Turn off informational label
  res2@gsnLeftString = ""
  res2@gsnRightString = ""
  res2@gsnDraw = False
  res2@gsnFrame = False
  res2@cnMonoFillScale = True
  res2@cnFillScaleF = 0.5

  res@gsnPolar             = "SH"
  res@mpMaxLatF            = -52.         ; specify max lat
  res@mpLandFillColor  = "grey"           ; choose color of continents.
  res@mpFillDrawOrder  = "PostDraw"       ; Fill continents later to cover up lines
  res@mpPerimDrawOrder  = "PostDraw"      ; Perimeter gets covered up by land
  res@gsnPolarLabelSpacing = 30.
  res@mpGridLatSpacingF    = 45.                ; change latitude  line spacing
  res@mpGridLonSpacingF    = 90.                ; change longitude line spacing

  res15per = True
  res15per@gsnDraw          = False     ; don't draw
  res15per@gsnFrame         = False     ; don't advance frame
  res15per@cnLevelSelectionMode =  "ExplicitLevels"
  res15per@cnInfoLabelOn    =  False
  res15per@gsnLeftString    =  ""
  res15per@tiXAxisString    = ""
  res15per@tiYAxisString    = ""
  res15per@cnLineThicknessF = 3.0       ; thicker contours
  res15per@cnLineLabelsOn   = False     ; no line labels
  res15per@trGridType = "TriangularMesh"

  res15per@cnLevels         =  (/15.,85./)
  res15per@cnLineColor = "white"

  resJFM = True
  resJFM = res15per
  resJFM@cnLineColor = "black"

  sp = signif
  sm = -1.*signif

  opt = True                                           ; resources for shading significance areas
  opt@gsnShadeFillType = "pattern"
  opt@gsnShadeFillScaleF = 1.3
  opt@gsnShadeMid = 7
;  opt@gsnShadeHigh = 17
;  opt@gsnShadeLow = 17

  aice@units = ""					; to prevent gsn_csm_contour from printing text for units?
  aice_JFM@units = ""

  letters = (/"a)","b)","c)","d)","e)"/)

  do ic=0,ncorr-1
     res@gsnLeftString = corr_yr1(ic)+"-"+corr_yr2(ic)+"~C~ ~C~"+letters(2*ic)
     do i=0,nNPP_season-1
        if (ic.eq.0) then
           res@gsnRightString = NPP_season(i)+" NPP~C~"
        else
           res@gsnRightString = ""
        end if
        plot(ic*nNPP_season+i) = gsn_csm_contour_map_polar(wks,Raice(ic,i,:,:),res)

        if (plot_signif) then
           plot2(ic*nNPP_season+i) = gsn_csm_contour(wks,Raice(ic,i,:,:),res2)
           plot2(ic*nNPP_season+i) = gsn_contour_shade(plot2(ic*nNPP_season+i),sm,sp,opt)
           overlay(plot(ic*nNPP_season+i),plot2(ic*nNPP_season+i))
        end if

        if (overlay_SIC) then
           plot_aice(ic*nNPP_season+i) = gsn_csm_contour(wks,aice(ic,:,:),res15per)
           overlay(plot(ic*nNPP_season+i),plot_aice(ic*nNPP_season+i))
        end if

        if ((overlay_summer_SIC).and.(i.eq.1)) then
           plot_JFM(ic*nNPP_season+i-1) = gsn_csm_contour(wks,aice_JFM(ic,:,:),resJFM)
           overlay(plot(ic*nNPP_season+i),plot_JFM(ic*nNPP_season+i-1))
        end if
        res@gsnLeftString = "   ~C~~C~"+letters(2*ic+i+1)
      end do
   end do

   pres = True
   pres@gsnFrame = False
   pres@txFontHeightF = 0.02
   pres@gsnPanelLabelBar  = True
   pres@lbLabelAutoStride = True
   pres@gsnMaximize     = True                 ; fill up the page

   pres@txString = ice_season+" SIC:NPP correlations"
   gsn_panel(wks,plot,(/ncorr,nNPP_season/),pres)
 
   frame(wks)

end

