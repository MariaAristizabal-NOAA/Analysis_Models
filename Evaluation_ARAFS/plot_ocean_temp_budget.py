## User input

file_temp_budget = "/scratch3/NCEPDEV/hurricane/scrub/Maria.Aristizabal/ARAFS_Tempo_coupled_AIGFS_EXP1/2026120100/00E/forecast/ocn_native_2026_12_01_03.nc" 
#file_temp_budget = "/scratch3/NCEPDEV/hurricane/scrub/Maria.Aristizabal/ARAFS_Tempo_coupled_AIGFS_EXP1/2026120100/00E/forecast/ocn_z_2026_12_01_03.nc" 

file_thkcello = "/scratch3/NCEPDEV/hurricane/scrub/Maria.Aristizabal/ARAFS_Tempo_coupled_AIGFS_EXP1/2026120100/00E/forecast/ocn_native_snap_2026_12_01_03.nc"
#file_thkcello = "/scratch3/NCEPDEV/hurricane/scrub/Maria.Aristizabal/ARAFS_Tempo_coupled_AIGFS_EXP1/2026120100/00E/forecast/ocn_z_snap_2026_12_01_03.nc"

file_coord =  "/scratch3/NCEPDEV/hurricane/scrub/Maria.Aristizabal/ARAFS_Tempo_coupled_AIGFS_EXP1/com/2026120100/00E/2026120100.arafs.mom6.f003.nc"  

cartopyDataDir =  "/scratch3/NCEPDEV/hwrf/noscrub/local/cartopy"

#############################################################################

import numpy as np
import xarray as xr
import matplotlib.pyplot as plt
import cartopy
import cartopy.crs as ccrs
import cartopy.feature as cfeature

# ==============================================================================
# Set Cartopy data_dir location
cartopy.config['data_dir'] = cartopyDataDir

# ==============================================================================
def find_nearest_ij(lat, lon, target_lat, target_lon):
    dlon = (lon - target_lon + 180) % 360 - 180
    dlat = lat - target_lat

    dist_sq = (dlon * np.cos(np.radians(target_lat)))**2 + dlat**2
    j, i = np.unravel_index(np.nanargmin(dist_sq), lat.shape)

    return j, i

# ==============================================================================

terms = ['opottemptend','T_advection_xy','Th_tendency_vert_remap',
         'boundary_forcing_heat_tendency','opottempdiff',
         'opottemppmdiff','frazil_heat_tendency']

ds = xr.open_dataset(file_temp_budget)

lhs = np.asarray(ds['opottemptend'])[0,:,:,:] + (-1)*np.asarray(ds['T_advection_xy'])[0,:,:,:] + (-1)*np.asarray(ds['Th_tendency_vert_remap'])[0,:,:,:] 

rhs = np.asarray(ds['boundary_forcing_heat_tendency'])[0,:,:,:] + np.asarray(ds['opottempdiff'])[0,:,:,:] + np.asarray(ds['frazil_heat_tendency'])[0,:,:,:] #+ np.asarray(ds['opottemppmdiff'])[0,:,:,:]

lhs_vert_sum = np.nansum(lhs,axis=0)
rhs_vert_sum = np.nansum(rhs,axis=0)

#residual = lhs_vert_sum - rhs_vert_sum
residual = np.nansum((lhs - rhs),axis=0)

ds_coord = xr.open_dataset(file_coord)

lon = np.asarray(ds_coord["geolon"])
lat = np.asarray(ds_coord["geolat"])
#depth = np.asarray(ds_coord['z_l'])

ds_depth = xr.open_dataset(file_thkcello)
depth = np.cumsum(np.asarray(ds_depth['thkcello'])[0,:,:,:],axis=0)

########## Budget closure ##########################

########## different levels
cflevels = np.arange(-800,801,100)
d=10
plt.figure()
cf = plt.contourf(lon, lat,lhs[d,:,:], cmap='bwr', extend='both', levels=cflevels,extendrect=True)
plt.colorbar(cf, orientation='vertical', extendrect=True,shrink=0.7)
plt.axis('scaled')
plt.title('Left Hand Side ($W/m^2$), Layer '+str(d))

plt.figure()
cf = plt.contourf(lon, lat,rhs[d,:,:], cmap='bwr', extend='both', levels=cflevels,extendrect=True)
plt.colorbar(cf, orientation='vertical', extendrect=True,shrink=0.7)
plt.axis('scaled')
plt.title('Right Hand Side ($W/m^2$), Layer '+str(d))

cflevels = np.arange(-10**-9,10.1**-9+10**-10,10**-10)
plt.figure()
cf = plt.contourf(lon, lat,rhs[d,:,:]-lhs[d,:,:], cmap='bwr', extend='both',levels=cflevels,extendrect=True)
plt.colorbar(cf, orientation='vertical', extendrect=True,shrink=0.7)
plt.axis('scaled')
plt.title('Residuel ($W/m^2$), Layer '+str(d))

############### Vertical heat budget 
plt.figure()
plt.plot(rhs[:,500,500],-1*depth[:,500,500],'.-',label='RHS')
plt.plot(lhs[:,500,500],-1*depth[:,500,500],'.-',label='LHS')
plt.plot(lhs[:,500,500]-rhs[:,500,500],-1*depth[:,500,500],'.-',label='Difference')
plt.legend()

############## Vertically integrated left hand side  
central_longitude = 180
cflevels = np.arange(-1200,1201,200)

fig = plt.figure()
ax = plt.axes(projection=ccrs.PlateCarree(central_longitude=central_longitude))
ax.axis('scaled')
cf = ax.contourf(lon, lat, lhs_vert_sum, cmap='bwr', extend='both', levels=cflevels, transform=ccrs.PlateCarree())
plt.colorbar(cf, orientation='vertical', pad=0.02, shrink=0.8, extendrect=True)
ax.set_extent([np.min(lon),np.max(lon),np.min(lat),np.max(lat)], crs=ccrs.PlateCarree())
plt.plot(lon[500,500],lat[500,500],'*',color='k',markersize=6,transform=ccrs.PlateCarree())

ax.add_feature(cfeature.BORDERS.with_scale('50m'), linewidth=0.3, facecolor='none', edgecolor='0.1')
ax.add_feature(cfeature.COASTLINE.with_scale('50m'), linewidth=0.3, facecolor='none', edgecolor='0.1')

gl = ax.gridlines(draw_labels=True, linewidth=0.3, color='0.1', alpha=0.6, linestyle=(0, (5, 10)))
gl.top_labels = False
gl.right_labels = False
gl.xlabel_style = {'size': 8, 'color': 'black'}
gl.ylabel_style = {'size': 8, 'color': 'black'}

title = '$\int$ Left Hand Side dz ($W/m^2$)'
ax.set_title(title, loc='center')

# Vertically integrated right hand side  
fig = plt.figure()
ax = plt.axes(projection=ccrs.PlateCarree(central_longitude=central_longitude))
ax.axis('scaled')
cf = ax.contourf(lon, lat, rhs_vert_sum, cmap='bwr', extend='both', levels=cflevels, transform=ccrs.PlateCarree())
plt.colorbar(cf, orientation='vertical', pad=0.02, shrink=0.8, extendrect=True)
ax.set_extent([np.min(lon),np.max(lon),np.min(lat),np.max(lat)], crs=ccrs.PlateCarree())
plt.plot(lon[500,500],lat[500,500],'*',color='k',markersize=6,transform=ccrs.PlateCarree())

ax.add_feature(cfeature.BORDERS.with_scale('50m'), linewidth=0.3, facecolor='none', edgecolor='0.1')
ax.add_feature(cfeature.COASTLINE.with_scale('50m'), linewidth=0.3, facecolor='none', edgecolor='0.1')

gl = ax.gridlines(draw_labels=True, linewidth=0.3, color='0.1', alpha=0.6, linestyle=(0, (5, 10)))
gl.top_labels = False
gl.right_labels = False
gl.xlabel_style = {'size': 8, 'color': 'black'}
gl.ylabel_style = {'size': 8, 'color': 'black'}

title = '$\int$ Right Hand Side ($W/m^2$)'
ax.set_title(title, loc='center')

############ Vertically integrated residual = lhs - rhs
#cflevels = np.arange(-10**-6,10.1**-6+10**-7,10**-7)
#cflevels = np.arange(-10**-5,10.1**-5+10**-6,10**-6)

cflevels = np.arange(-1.0,1.1,0.2)
plt.figure()
cf = plt.contourf(lon, lat, residual, cmap='bwr', extend='both', levels=cflevels,extendrect=True)
plt.colorbar(cf, orientation='vertical', extendrect=True,shrink=0.7,ticks=cflevels)
plt.axis('scaled')
plt.title('$\int$ Residual dz ($W/m^2$)')

'''
fig = plt.figure()
ax = plt.axes(projection=ccrs.PlateCarree(central_longitude=central_longitude))
ax.axis('scaled')
cf = ax.contourf(lon, lat, residual, cmap='bwr', extend='both', levels=cflevels,transform=ccrs.PlateCarree())
plt.colorbar(cf, orientation='vertical', pad=0.02, shrink=0.8, extendrect=True)
ax.set_extent([np.min(lon),np.max(lon),np.min(lat),np.max(lat)], crs=ccrs.PlateCarree())

ax.add_feature(cfeature.BORDERS.with_scale('50m'), linewidth=0.3, facecolor='none', edgecolor='0.1')
ax.add_feature(cfeature.COASTLINE.with_scale('50m'), linewidth=0.3, facecolor='none', edgecolor='0.1')

gl = ax.gridlines(draw_labels=True, linewidth=0.3, color='0.1', alpha=0.6, linestyle=(0, (5, 10)))
gl.top_labels = False
gl.right_labels = False
gl.xlabel_style = {'size': 8, 'color': 'black'}
gl.ylabel_style = {'size': 8, 'color': 'black'}

title = '$\int$ Residual dz ($W/m^2$)'
ax.set_title(title, loc='center')
'''

############### Individual terms #########################
d=0
cflevels = np.arange(-800,801,100)
plt.figure()
cf = plt.contourf(lon, lat, np.asarray(ds['opottemptend'])[0,d,:,:], cmap='bwr', extend='both', levels=cflevels,extendrect=True)
plt.colorbar(cf, orientation='vertical', extendrect=True,shrink=0.7)
plt.axis('scaled')
plt.title('opottemptend ($W/m^2$)')

cflevels = np.arange(-100,101,10)
plt.figure()
cf = plt.contourf(lon, lat, np.asarray(ds['opottemptend'])[0,d,:,:], cmap='bwr', extend='both', levels=cflevels,extendrect=True)
plt.colorbar(cf, orientation='vertical', extendrect=True,shrink=0.7)
plt.axis('scaled')
plt.title('opottemptend ($W/m^2$)')

cflevels = np.arange(-800,801,100)
plt.figure()
cf = plt.contourf(lon, lat, np.asarray(ds['T_advection_xy'])[0,d,:,:], cmap='bwr', extend='both', levels=cflevels,extendrect=True)
plt.colorbar(cf, orientation='vertical', extendrect=True,shrink=0.7)
plt.axis('scaled')
plt.title('T_advection_xy ($W/m^2$)')

cflevels = np.arange(-800,801,100)
plt.figure()
cf = plt.contourf(lon, lat, np.asarray(ds['Th_tendency_vert_remap'])[0,d,:,:], cmap='bwr', extend='both', levels=cflevels,extendrect=True)
plt.colorbar(cf, orientation='vertical', extendrect=True,shrink=0.7)
plt.axis('scaled')
plt.title('Th_tendency_vert_remap ($W/m^2$)')

cflevels = np.arange(-800,801,100)
plt.figure()
cf = plt.contourf(lon, lat, np.asarray(ds['T_advection_xy'])[0,d,:,:] + np.asarray(ds['Th_tendency_vert_remap'])[0,0,:,:], cmap='bwr', extend='both', levels=cflevels,extendrect=True)
plt.colorbar(cf, orientation='vertical', extendrect=True,shrink=0.7)
plt.axis('scaled')
plt.title('T_advection_xy + Th_tendency_vert_remap ($W/m^2$)')

cflevels = np.arange(-800,801,100)
plt.figure()
cf = plt.contourf(lon, lat, np.asarray(ds['boundary_forcing_heat_tendency'])[0,d,:,:], cmap='bwr', extend='both', levels=cflevels,extendrect=True)
plt.colorbar(cf, orientation='vertical', extendrect=True,shrink=0.7)
plt.axis('scaled')
plt.title('boundary_forcing_heat_tendency ($W/m^2$)')

cflevels = np.arange(-800,801,100)
plt.figure()
cf = plt.contourf(lon, lat, np.asarray(ds['opottempdiff'])[0,d,:,:], cmap='bwr', extend='both', levels=cflevels,extendrect=True)
plt.colorbar(cf, orientation='vertical', extendrect=True,shrink=0.7)
plt.axis('scaled')
plt.title('opottempdiff ($W/m^2$)')

cflevels = np.arange(-800,801,100)
plt.figure()
cf = plt.contourf(lon, lat, np.asarray(ds['frazil_heat_tendency'])[0,d,:,:], cmap='bwr', extend='both', levels=cflevels,extendrect=True)
plt.colorbar(cf, orientation='vertical', extendrect=True,shrink=0.7)
plt.axis('scaled')
plt.title('frazil_heat_tendency ($W/m^2$)')

cflevels = np.arange(-800,801,100)
cflevels = np.arange(-400,401,50)
plt.figure()
cf = plt.contourf(lon, lat, np.asarray(ds['latent'])[0,:,:], cmap='bwr', extend='both', levels=cflevels,extendrect=True)
plt.colorbar(cf, orientation='vertical', extendrect=True,shrink=0.7)
plt.axis('scaled')
plt.title('Latent ($W/m^2$)')

cflevels = np.arange(-800,801,100)
plt.figure()
cf = plt.contourf(lon, lat, np.asarray(ds['sensible'])[0,:,:], cmap='bwr', extend='both', levels=cflevels,extendrect=True)
plt.colorbar(cf, orientation='vertical', extendrect=True,shrink=0.7)
plt.axis('scaled')
plt.title('Sensible ($W/m^2$)')

cflevels = np.arange(-800,801,100)
plt.figure()
cf = plt.contourf(lon, lat, np.asarray(ds['SW'])[0,:,:], cmap='bwr', extend='both', levels=cflevels,extendrect=True)
plt.colorbar(cf, orientation='vertical', extendrect=True,shrink=0.7)
plt.axis('scaled')
plt.title('Short Wave ($W/m^2$)')

cflevels = np.arange(-800,801,100)
plt.figure()
cf = plt.contourf(lon, lat, np.asarray(ds['LW'])[0,:,:], cmap='bwr', extend='both', levels=cflevels,extendrect=True)
plt.colorbar(cf, orientation='vertical', extendrect=True,shrink=0.7)
plt.axis('scaled')
plt.title('Long Wave ($W/m^2$)')

cflevels = np.arange(-800,801,100)
plt.figure()
cf = plt.contourf(lon, lat, np.asarray(ds['heat_content_surfwater'])[0,:,:], cmap='bwr', extend='both', levels=cflevels,extendrect=True)
plt.colorbar(cf, orientation='vertical', extendrect=True,shrink=0.7)
plt.axis('scaled')
plt.title('heat_content_surfwater ($W/m^2$)')

cflevels = np.arange(-800,801,100)
total_rad_fluxes = np.asarray(ds['latent'])[0,:,:] + np.asarray(ds['sensible'])[0,:,:] + np.asarray(ds['SW'])[0,:,:] + np.asarray(ds['LW'])[0,:,:] + np.asarray(ds['heat_content_surfwater'])[0,:,:]
plt.figure()
cf = plt.contourf(lon, lat, total_rad_fluxes, cmap='bwr', extend='both', levels=cflevels,extendrect=True)
plt.colorbar(cf, orientation='vertical', extendrect=True,shrink=0.7)
plt.axis('scaled')
plt.title('Total Radiation Fluxes ($W/m^2$)')

j1, i1 = find_nearest_ij(lat, lon, 10, -170)
j2, i2 = find_nearest_ij(lat, lon, 30, -135)
j3, i3 = find_nearest_ij(lat, lon, 40.1, -163.4)
plt.plot(lon[j1,i1],lat[j1,i1],'*',color='k',markersize=6)
plt.plot(lon[j2,i2],lat[j2,i2],'*',color='k',markersize=6)
plt.plot(lon[j3,i3],lat[j3,i3],'*',color='k',markersize=6)

cflevels = np.arange(-800,801,100)
boundary_forcing_heat_tendency_vert_sum = np.nansum(np.asarray(ds['boundary_forcing_heat_tendency'])[0,:,:,:],axis=0)
plt.figure()
cf = plt.contourf(lon, lat, boundary_forcing_heat_tendency_vert_sum, cmap='bwr', extend='both', levels=cflevels,extendrect=True)
plt.colorbar(cf, orientation='vertical', extendrect=True,shrink=0.7)
plt.axis('scaled')
plt.title('$\int$ boundary_forcing_heat_tendency dz ($W/m^2$)')

cflevels = np.arange(-800,801,100)
diff_fluxes = boundary_forcing_heat_tendency_vert_sum - total_rad_fluxes
plt.figure()
cf = plt.contourf(lon, lat, diff_fluxes, cmap='bwr', extend='both',extendrect=True)
plt.colorbar(cf, orientation='vertical', extendrect=True,shrink=0.7)
plt.axis('scaled')
plt.title('$\int$ boundary_forcing_heat_tendency dz - \n Total Radiation Fluxes ($W/m^2$)')

############### Vertical heat budget
i=i3
j=j3
plt.subplots(figsize=(7,10))
plt.plot(np.asarray(ds['opottemptend'])[0,:,j,i],-1*depth[:,j,i],'.-',label='opottemptend')
plt.plot(np.asarray(ds['T_advection_xy'])[0,:,j,i],-1*depth[:,j,i],'.-',label='T_advection_xy')
plt.plot(np.asarray(ds['Th_tendency_vert_remap'])[0,:,j,i],-1*depth[:,j,i],'.-',label='Th_tendency_vert_remap')
plt.plot(np.asarray(ds['boundary_forcing_heat_tendency'])[0,:,j,i],-1*depth[:,j,i],'.-',label='boundary_forcing_heat_tendency')
plt.plot(np.asarray(ds['opottempdiff'])[0,:,j,i],-1*depth[:,j,i],'.-',label='opottempdiff')
plt.plot(np.asarray(ds['frazil_heat_tendency'])[0,:,j,i],-1*depth[:,j,i],'.-',label='frazil_heat_tendency')
plt.legend()
plt.ylabel('Depth (m)')
plt.xlabel('Heat Budget Terms ($W/m^2$)')

plt.subplots(figsize=(7,10))
plt.plot(np.asarray(ds['opottemptend'])[0,:,j,i],-1*depth[:,j,i],'.-',label='opottemptend')
plt.plot(np.asarray(ds['T_advection_xy'])[0,:,j,i]+np.asarray(ds['Th_tendency_vert_remap'])[0,:,j,i],-1*depth[:,500,500],'.-',label='-(T_advection_xy + Th_tendency_vert_remap)')
plt.plot(np.asarray(ds['boundary_forcing_heat_tendency'])[0,:,j,i],-1*depth[:,j,i],'.-',label='boundary_forcing_heat_tendency')
plt.plot(np.asarray(ds['opottempdiff'])[0,:,j,i],-1*depth[:,j,i],'.-',label='opottempdiff')
plt.plot(np.zeros(len(depth[:,j,i])),-1*depth[:,j,i],'-k')
plt.legend()
plt.ylabel('Depth (m)')
plt.xlabel('Heat Budget Terms ($W/m^2$)')
plt.ylim([-200,5])
plt.xlim([-200,200])


