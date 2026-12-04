## User input

file_temp_budget = "/scratch3/NCEPDEV/hurricane/scrub/Maria.Aristizabal/ARAFS_Tempo_coupled_AIGFS_NRT/com/2026120100/00E/ocn_mean_2026_12_02_03.nc"  

file_coord =  "/scratch3/NCEPDEV/hurricane/scrub/Maria.Aristizabal/ARAFS_Tempo_coupled_AIGFS_NRT/com/2026120100/00E/2026120100.arafs.mom6.f024.nc"  

#############################################################################

import numpy as np
import xarray as xr
import matplotlib.pyplot as plt
import cartopy.crs as ccrs
import cartopy.feature as cfeature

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
depth = np.asarray(ds_coord['z_l'])

########## Budget closure ##########################

# Vertical heat budget 
plt.figure()
plt.plot(rhs[:,500,500],-1*depth,'.-',label='RHS')
plt.plot(lhs[:,500,500],-1*depth,'.-',label='LHS')
plt.plot(lhs[:,500,500]-rhs[:,500,500],-1*depth,'.-',label='Difference')
plt.legend()

'''
# Vertically integrated left hand side  
central_longitude = 180
cflevels = np.arange(-1200,1201,200)

fig = plt.figure()
ax = plt.axes(projection=ccrs.PlateCarree(central_longitude=central_longitude))
ax.axis('scaled')
cf = ax.contourf(lon, lat, lhs_vert_sum, cmap='bwr', extend='both', levels=cflevels, transform=ccrs.PlateCarree())
plt.colorbar(cf, orientation='vertical', pad=0.02, shrink=0.8, extendrect=True)
ax.set_extent([np.min(lon),np.max(lon),np.min(lat),np.max(lat)], crs=ccrs.PlateCarree())

ax.add_feature(cfeature.BORDERS.with_scale('50m'), linewidth=0.3, facecolor='none', edgecolor='0.1')
ax.add_feature(cfeature.COASTLINE.with_scale('50m'), linewidth=0.3, facecolor='none', edgecolor='0.1')

gl = ax.gridlines(draw_labels=True, linewidth=0.3, color='0.1', alpha=0.6, linestyle=(0, (5, 10)))
gl.top_labels = False
gl.right_labels = False
gl.xlabel_style = {'size': 8, 'color': 'black'}
gl.ylabel_style = {'size': 8, 'color': 'black'}

title = 'Left Hand Side ($W/m^2$)'
ax.set_title(title, loc='center')

# Vertically integrated right hand side  
fig = plt.figure()
ax = plt.axes(projection=ccrs.PlateCarree(central_longitude=central_longitude))
ax.axis('scaled')
cf = ax.contourf(lon, lat, rhs_vert_sum, cmap='bwr', extend='both', levels=cflevels, transform=ccrs.PlateCarree())
plt.colorbar(cf, orientation='vertical', pad=0.02, shrink=0.8, extendrect=True)
ax.set_extent([np.min(lon),np.max(lon),np.min(lat),np.max(lat)], crs=ccrs.PlateCarree())

ax.add_feature(cfeature.BORDERS.with_scale('50m'), linewidth=0.3, facecolor='none', edgecolor='0.1')
ax.add_feature(cfeature.COASTLINE.with_scale('50m'), linewidth=0.3, facecolor='none', edgecolor='0.1')

gl = ax.gridlines(draw_labels=True, linewidth=0.3, color='0.1', alpha=0.6, linestyle=(0, (5, 10)))
gl.top_labels = False
gl.right_labels = False
gl.xlabel_style = {'size': 8, 'color': 'black'}
gl.ylabel_style = {'size': 8, 'color': 'black'}

title = 'Right Hand Side ($W/m^2$)'
ax.set_title(title, loc='center')
'''

'''
# Vertically integrated residual = lhs - rhs
cflevels = np.arange(-10**-6,10.1**-6+10**-7,10**-7)
cflevels = np.arange(-10**-5,10.1**-5+10**-6,10**-6)
plt.figure()
plt.contourf(residual,levels=cflevels)
plt.colorbar()
#plt.contourf(lon,lat,residual,levels=cflevels)
'''

'''
fig = plt.figure()
ax = plt.axes(projection=ccrs.PlateCarree(central_longitude=central_longitude))
ax.axis('scaled')
cf = ax.contourf(lon, lat, residual, cmap='bwr', extend='both', levels=cflevels, transform=ccrs.PlateCarree())
plt.colorbar(cf, orientation='vertical', pad=0.02, shrink=0.8, extendrect=True)
ax.set_extent([np.min(lon),np.max(lon),np.min(lat),np.max(lat)], crs=ccrs.PlateCarree())

ax.add_feature(cfeature.BORDERS.with_scale('50m'), linewidth=0.3, facecolor='none', edgecolor='0.1')
ax.add_feature(cfeature.COASTLINE.with_scale('50m'), linewidth=0.3, facecolor='none', edgecolor='0.1')

gl = ax.gridlines(draw_labels=True, linewidth=0.3, color='0.1', alpha=0.6, linestyle=(0, (5, 10)))
gl.top_labels = False
gl.right_labels = False
gl.xlabel_style = {'size': 8, 'color': 'black'}
gl.ylabel_style = {'size': 8, 'color': 'black'}

title = 'Residual = LHS - RHS ($W/m^2$)'
ax.set_title(title, loc='center')
'''

############### Individual terms #########################
cflevels = np.arange(-800,801,100)
plt.figure()
cf = plt.contourf(lon, lat, np.asarray(ds['opottemptend'])[0,0,:,:], cmap='bwr', extend='both', levels=cflevels,extendrect=True)
plt.colorbar(cf, orientation='vertical', extendrect=True,shrink=0.7)
plt.axis('scaled')
plt.title('opottemptend ($W/m^2$)')

cflevels = np.arange(-800,801,100)
plt.figure()
cf = plt.contourf(lon, lat, np.asarray(ds['T_advection_xy'])[0,0,:,:], cmap='bwr', extend='both', levels=cflevels,extendrect=True)
plt.colorbar(cf, orientation='vertical', extendrect=True,shrink=0.7)
plt.axis('scaled')
plt.title('T_advection_xy ($W/m^2$)')

cflevels = np.arange(-800,801,100)
plt.figure()
cf = plt.contourf(lon, lat, np.asarray(ds['Th_tendency_vert_remap'])[0,0,:,:], cmap='bwr', extend='both', levels=cflevels,extendrect=True)
plt.colorbar(cf, orientation='vertical', extendrect=True,shrink=0.7)
plt.axis('scaled')
plt.title('Th_tendency_vert_remap ($W/m^2$)')

cflevels = np.arange(-800,801,100)
plt.figure()
cf = plt.contourf(lon, lat, np.asarray(ds['T_advection_xy'])[0,0,:,:] + np.asarray(ds['Th_tendency_vert_remap'])[0,0,:,:], cmap='bwr', extend='both', levels=cflevels,extendrect=True)
plt.colorbar(cf, orientation='vertical', extendrect=True,shrink=0.7)
plt.axis('scaled')
plt.title('T_advection_xy + Th_tendency_vert_remap ($W/m^2$)')


cflevels = np.arange(-800,801,100)
plt.figure()
cf = plt.contourf(lon, lat, np.asarray(ds['boundary_forcing_heat_tendency'])[0,0,:,:], cmap='bwr', extend='both', levels=cflevels,extendrect=True)
plt.colorbar(cf, orientation='vertical', extendrect=True,shrink=0.7)
plt.axis('scaled')
plt.title('boundary_forcing_heat_tendency ($W/m^2$)')

cflevels = np.arange(-800,801,100)
plt.figure()
cf = plt.contourf(lon, lat, np.asarray(ds['opottempdiff'])[0,0,:,:], cmap='bwr', extend='both', levels=cflevels,extendrect=True)
plt.colorbar(cf, orientation='vertical', extendrect=True,shrink=0.7)
plt.axis('scaled')
plt.title('opottempdiff ($W/m^2$)')

cflevels = np.arange(-800,801,100)
plt.figure()
cf = plt.contourf(lon, lat, np.asarray(ds['opottemppmdiff'])[0,0,:,:], cmap='bwr', extend='both', levels=cflevels,extendrect=True)
plt.colorbar(cf, orientation='vertical', extendrect=True,shrink=0.7)
plt.axis('scaled')
plt.title('opottemppmdiff ($W/m^2$)')

cflevels = np.arange(-800,801,100)
plt.figure()
cf = plt.contourf(lon, lat, np.asarray(ds['frazil_heat_tendency'])[0,0,:,:], cmap='bwr', extend='both', levels=cflevels,extendrect=True)
plt.colorbar(cf, orientation='vertical', extendrect=True,shrink=0.7)
plt.axis('scaled')
plt.title('frazil_heat_tendency ($W/m^2$)')



