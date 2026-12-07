from numpy import transpose, array, amax, amin, isfinite, full, nan, diff, trapz, nanmax
from matplotlib.pyplot import subplots, Normalize, colorbar, axes, ion, show, Line2D
from matplotlib.cm import ScalarMappable
from matplotlib.widgets import Slider, CheckButtons, Button
from matplotlib.colors import LinearSegmentedColormap
from scipy.interpolate import RegularGridInterpolator
from copy import deepcopy
from .slider_ax import slider_axes

default_settings = {"plot_type": "2D",
		"reader": None,
		"suptitle": None,
		"eqbm_style": "title",
		"x_axis_type": "beta_prime",
		"y_axis_type": "shear",
		"z_axis_type": "quasilinear",
		"z_slider": {"scale": 100, "max": None},
		"run": {},
		"contour": {'value': 'eqbm', 'margin': 1, 'colour': 'b', 'type': 0},
		"alpha": False,
		"options": [False,False,False,True,False,False,True],
		"fontsizes": {"title": 13, "ch_box": 8,"axis": 17,"suptitle": 20},
		"visible": {"z_slider": True, "op_box": True, "suptitle": True, "title": True},
		"cdict": {"red": ((0.0, 1, 1),(1.0, 0.8, 0.8)),
			"green": ((0.0, 1, 1),(1.0, 0.0, 0.0)),
			"blue": ((0.0, 1, 1),(1.0, 0.0, 0.0))},
		"marker": {"size": 8, "width": 3},
		"ibm_val": 100,
		"highlights": [],
}

slider_settings = {"slider_1": {"axis": [0.15, 0.01, 0.5, 0.03]},
		"slider_2": {"axis": [0.15, 0.05, 0.5, 0.03]},
		"dims": None,
		"visible": {"slider_1": True, "slider_2": True, "slider_3": False, "slider_4": False, "slider_5": False, "slider_6": False, "slider_7": False, "slider_8": False, "slider_9": False},
}

class plot_2d(object):
	def __init__(self, reader, settings = {}, sliders = None):	
		self.reader = reader
		self.sliders = sliders
		settings['reader'] = self.reader.filename
		
		self._valid_eqbm_styles = ["title",0,"split",1,"point",2,"title numless",3,"point numless",4]
		self._options = ["Show ID","Global Axis Limits","Global Colourbar","Show Equillibrium","Show Ideal","Draw Contour","Overwrite IBM"]

		self.settings = {}
		defaults = deepcopy(default_settings)
		for key in settings:
			if key not in defaults:
				print(f"ERROR: {key} not found")
			else:
				self.settings[key] = settings[key]
		for key in defaults:
			if key not in self.settings:
				self.settings[key] = defaults[key]
			elif type(self.settings[key]) == dict and key != 'cdict':
				for skey in defaults[key]:
					if skey not in self.settings[key]:
						self.settings[key][skey] = defaults[key][skey]
		
		if self['eqbm_style'] not in self._valid_eqbm_styles:
			print("ERROR: eqbm_style not found, valid styles = {self._valid_eqbm_styles}")
			self.settings['eqbm_style'] = "title"
		
		self.ky_min = self.ky_max = None
		self.ql_adjustable = False
		self.ql_scale = False
		
		self.open_plot()
		
	def __getitem__(self, key):
		if key in self.settings:
			return self.settings[key]
		else:
			print(f"ERROR: {key} not found")
		
	def save_plot(self, filename = None):
		if filename is None:
			filename = f"self['z_axis_type']_{self['slider_1']['id']}_{self['slider_2']['id']}"
		self.fig.savefig(filename)
		
	def open_plot(self):
		self.fig, self.ax = subplots(figsize=(9,7))
		if self['suptitle']:
			self.fig.suptitle(self['suptitle'],fontsize=self['fontsizes']['suptitle'],visible=self['visible']['suptitle'])
		
		self.dims = [x for x in self.reader.inputs.dim_order if x not in [self['x_axis_type'],self['y_axis_type'],self['z_axis_type']]]
		for dim in [x for x in self.dims if x not in self.settings['run']]:
			self.settings['run'][dim] = self.reader.dimensions[dim].values[0]

		self.ch_axes = axes([0.75, 0.01, 0.09, 0.09],frame_on = False,visible=self['visible']['op_box'])
		self.options = CheckButtons(self.ch_axes, self._options, self['options'])
		self.options.on_clicked(self.draw_fig)
		self.set_options_fontsize(self['fontsizes']['ch_box'])
		
		self._load_x_axis(self['x_axis_type'])
		self._load_y_axis(self['y_axis_type'])
		self._load_z_axis(self['z_axis_type'])
		
		if self.sliders in [None,'seperate']:
			self.fig.subplots_adjust(bottom=0.15)
			if self.sliders == 'seperate':
				self.sliders = slider_axes(reader=self.reader)
			else:
				slider_defaults = deepcopy(slider_settings)
				slider_defaults['dims'] = self.dims
				self.sliders = slider_axes(reader=self.reader,settings=slider_defaults,ax=self.ax)
		self.sliders.add_plot(self)

		self.cmap = LinearSegmentedColormap('WhRd', self.settings['cdict'])
		blank_norm = Normalize(vmin=-1,vmax=1)
		self.cbar = colorbar(ScalarMappable(norm = blank_norm), ax = self.ax)
		
		self._sliders = {}
		self.z_axes = axes([0.9, 0.13, 0.01, 0.73],visible=self['visible']['z_slider'])
		self._sliders['z_slider'] = Slider(self.z_axes, 'Scale', 0, 100, valinit = self['z_slider']['scale'], valstep = 1, orientation = 'vertical')
		self._sliders['z_slider'].on_changed(self.draw_fig)
					
		ion()
		self.draw_fig()
		show()
	
	def set_slider(self, num = None, key = None, dimension_type = None):
		self.sliders.set_slider(num = num, key = key, dimension_type = dimension_type)
		
	def _load_x_axis(self, axis_type):
		if axis_type not in ['beta_prime','alpha','p_prime']:
			print("ERROR: axis_type not found, valid types ['beta_prime','alpha','p_prime']")
			return
			
		self.settings['x_axis_type'] = axis_type
		
		if axis_type in ['alpha']:
			self._x_axis_label = r'$\alpha$'
		else:
			self.x_axis = self.reader.dimensions[axis_type].values
			self._x_axis_label = self.reader.dimensions[axis_type].axis_label
			
	def set_x_axis_type(self, axis_type):
		self._load_x_axis(axis_type)
		self.draw_fig()
	
	def toggle_alpha(self):
		self.settings['alpha'] = not self.settings['alpha']
		self._x_axis_label = r'$\alpha$'
		self.draw_fig()
	
	def _load_y_axis(self, axis_type):
		if axis_type not in ['shear','current','q_prime']:
			print("ERROR: axis_type not found, valid types ['shear','current','q_prime']")
			return
			
		self.settings['y_axis_type'] = axis_type
		
		if axis_type in ['current']:
			print("Not yet implimented")
		else:
			self.y_axis = self.reader.dimensions[axis_type].values
			self._y_axis_label = self.reader.dimensions[axis_type].axis_label
			
	def set_y_axis_type(self, axis_type):
		self._load_y_axis(axis_type)
		self.draw_fig()
	
	def _load_z_axis(self, axis_type):
		if axis_type not in ['growth_rate','growth_rate_norm','mode_frequency','quasilinear','ql_norm','ql_metric','heat_flux_tot','heat_flux','sum_growth_rate_ky2','ql_flex']:
			print("ERROR: axis_type not found, valid types ['growth_rate','growth_rate_norm','ql_norm','ql_metric','mode_frequency','heat_flux_tot','heat_flux',sum_growth_rate_ky2']")
			return
			
		self.settings['z_axis_type'] = axis_type
		if axis_type in ['quasilinear','heat_flux_tot'] and 'ky' in self['run']:
			del(self.settings['run']['ky'])
		
		
		if axis_type in ['growth_rate']:
			self._z_axis_label = r'$\gamma$'
		elif axis_type in ['growth_rate_norm']:
			self._z_axis_label = r'$\gamma/k_{y}^{2}$'
		elif axis_type in ['mode_frequency']:
			self._z_axis_label = "Mode Frequency"
		elif axis_type in ['ql_norm']:
			self._z_axis_label = "QL norm"
		elif axis_type in ['ql_metric']:
			self._z_axis_label = "QL norm (gs2)"
		elif axis_type in ['quasilinear']:
			self._z_axis_label = "Quasilinear Metric"
			self.dims = [x for x in self.dims if x not in ['ky']]#&theta0
			if 'ky' in self['run']:
				self.settings['run'].pop('ky')
			#remove ky sliders
			#if 'theta0' in self['run']:
				#self.settings['run'].pop('theta0')
		elif axis_type in ['heat_flux_tot']:
			self._z_axis_label = "Heat Flux"
			self.dims = [x for x in self.dims if x not in ['ky']]#&theta0
			if 'ky' in self['run']:
				self.settings['run'].pop('ky')
			#remove ky sliders
			#if 'theta0' in self['run']:
				#self.settings['run'].pop('theta0')
		elif axis_type in ['heat_flux']:
			self._z_axis_label = "Heat Flux"
		elif axis_type in ['sum_growth_rate_ky2']:
			self._z_axis_label = r'$\u222B\gamma/k_{y}^{2}$'
		elif axis_type in ['ql_flex']:
			self._z_axis_label = 'Custom QL Metric'
			self.make_adjustable()
			self.ql_scale = None
		self.calculate_z()
			
	def set_z_axis_type(self, axis_type):
		self._load_z_axis(axis_type)
		self.draw_fig()
	
	def set_max(self, val = None):
		self.settings['z_slider']['max'] = val
		self.draw_fig()
	
	def set_visible(self, key, val = None):
		if key not in self['visible']:
			print(f"ERROR: key not found, valid keys: {list(self['visible'].keys())} {list(self.sliders['visible'].keys())}")
			return
		
		if 'slider_' in key:
			self.sliders.set_visible(key=key,val=val)	
		else:
			if val not in [True,False]:
				val = not self['visible'][key]
			self.settings['visible'][key] = val
			if key == 'z_slider':
				self.z_axes.set_visible(self['visible']['z_slider'])
			elif key == 'op_box':
				self.ch_axes.set_visible(self['visible']['op_box'])
			elif key == 'suptitle':
				self.fig._suptitle.set_visible(self['visible']['suptitle'])
			elif key == 'title':
				self.ax.legend_.set_visible(self['visible']['title'])
			
	def set_options_fontsize(self, fontsize):
		self.settings['fontsizes']['cbox'] = fontsize
		for text in self.options.labels:
			text.set_fontsize(fontsize)
	
	def set_axis_fontsize(self, fontsize):
		self.settings['fontsizes']['axis'] = fontsize
		self.ax.xaxis.label.set_fontsize(fontsize)
		self.ax.yaxis.label.set_fontsize(fontsize)
		self.fig.canvas.draw_idle()
		
	def set_title_fontsize(self, fontsize):
		self.settings['fontsizes']['title'] = fontsize
		self.draw_fig()
		
	def set_suptitle_fontsize(self, fontsize):
		self.settings['fontsizes']['suptitle'] = fontsize
		self.fig._suptitle.set_fontsize(fontsize)
		
	def set_suptitle(self, title):
		self.settings['suptitle'] = title
		self.fig.suptitle(title,fontsize=self.settings['fontsizes']['suptitle'])
	
	def set_eqbm_style(self, eqbm_style):
		if eqbm_style in self._valid_eqbm_styles:
			self.settings['eqbm_style'] = eqbm_style
			self.draw_fig()
		else:
			print(f"ERROR: eqbm_style not found, valid styles = {self._valid_eqbm_styles}")
			
	def set_contour_type(self, contour_type):
		if contour_type in [0,1]:
			self.settings['contour']['type'] = contour_type
			self.draw_fig()
		else:
			print(f"ERROR: contour type not found, valid styles = {0,1}")
	
	def set_option(self, option, value):
		if type(option) == str:
			if option not in self._options:
				print(f"ERROR: option not found, valid = {self._options}")
				return
			else:
				option = self._options.index(option)
		if option >= len(self._options):
			print("ERROR: index out of bounds")
			return
		if self.options.get_status()[option] != value:
			self.settings['options'][option] = value
			self.options.set_active(option)
	
	def set_options(self, values):
		if len(values) >= len(self._options):
			print("ERROR: list too long")
		for i, val in enumerate(values):
			if self.options.get_status()[i] != val:
				self.options.set_active(i)
				self.settings['options'][i] = val
	
	def set_cdict(self, cdict):
		self.settings['cdict'] = cdict
		self.cmap = LinearSegmentedColormap('User', self.settings['cdict'])
		self.draw_fig()
	
	def set_contour(self, cont_val):
		if type(cont_val) == str:
			self.settings['contour']['value'] = 'eqbm'
			self.draw_fig()
		elif type(cont_val) in [float,int]:
			self.settings['contour']['value'] = cont_val
			self.draw_fig()
		else:
			print("ERROR: invalid contour_value: valid = 'eqbm' or float/int value")
	
	def set_contour_margin(self, marg_val):
		if 0 < marg_val <= 100:
			self.settings['contour']['margin'] = marg_val
			self.draw_fig()
		else:
			print("ERROR: contour_margin_per must be > 0 and <= 100")

	def make_ql_flex(self, flex=None, mul=1.5,boundary=1.5):
		self.ql_adjustable = True
		self.ql_scale = None
		self.settings['z_axis_type'] = 'ql_flex'
		self.ql_flex(flex=flex,mul=mul)

	def ql_flex(self, flex=None, mul=1.5,boundary=1.5):
		for r in self.reader.get_all_runs():
			rid = self.reader.get_run_id(r)
			if rid is not None and flex is not None:
				self.reader.data['gyro'][rid]['ql_flex'] = flex(r,self.reader,mul=mul)
			elif rid is not None:
				self.reader.data['gyro'][rid]['ql_flex'] = self._flex(r,mul=mul,boundary=boundary)
		self.calculate_z()
		self.draw_fig()

	def _flex(self,r,mul=1.5,boundary=1.5):
		ky = r['ky']
		
		if ky < 0.1:
			return 0
		elif 0.1 <= ky <= boundary:
			return self.reader('ql_norm',r)
		else:
			return self.reader('growth_rate_ky2',r)*mul

	def rescale(self, val=100):
		self.settings['ibm_val'] = -1
		self.calculate_z()
		self.set_max(self._z_max)
		self.settings['ibm_val'] = val
		self.calculate_z()
		self.draw_fig()

	def make_adjustable(self):
		self.ql_adjustable = True
		self.kys = self.reader['ky']
		self.ky_min = self.kys[0]
		self.ky_max = self.kys[-1]

		sfig, sax = subplots()
		sfig.set_figheight(3)
		sax.set_axis_off()
		ax1 = sfig.add_axes(([0.2,0.8,0.7,0.05]))
		ax2 = sfig.add_axes(([0.2,0.6,0.7,0.05]))
		global slmin
		global slmax
		slmin = Slider(ax1, f"ky_min index:", 0, len(self.kys)-1, valinit = 0, valstep = 1)
		slmax = Slider(ax2, f"ky_max index:", 0, len(self.kys)-1, valinit = len(self.kys)-1, valstep = 1)
		
		txtax = sfig.add_axes(([0.2,0.4,0.7,0.05]))
		txtax.set_axis_off()

		def update(val = None):
			self.ky_min = self.kys[slmin.val]
			self.ky_max = self.kys[slmax.val]
			txtax.cla()
			txtax.set_axis_off()
			txtax.text(0.2,0,f"ky_min: {self.kys[slmin.val]}, ky_max: {self.kys[slmax.val]}")

		def redraw(val = None): #Not working for some reason
			self.calculate_z()
			self.draw_fig()
			
		slmin.on_changed(update)
		slmax.on_changed(update)

		butax = sfig.add_axes(([0.2,0.2,0.7,0.05]))
		global ubut
		ubut = Button(butax,"Update")
		ubut.on_clicked(redraw)

		update()

	def _make_scaleable(self):
		self.ql_scale = [1 for x in self.reader['ky']]
	
	def calculate_z(self):
		z = full((len(self.reader.dimensions[self['x_axis_type']]),len(self.reader.dimensions[self['y_axis_type']])),nan)
		if self.options.get_status()[6]:
			if 'psin' in self['run']:
				psiN = self['run']['psin']
			else:
				psiN = self.reader.single_parameters['psin'].values[0]
			if 'theta0' in self['run']:
				theta0 = self['run']['theta0']
			else:
				theta0 = list(self.reader.data['_ideal_keys']['theta0'].keys())[0]
			irun_id = self.reader.get_run_id(run={'psin': psiN,'theta0': theta0}, keys='_ideal_keys')
		for x_id, x_value in enumerate(self.x_axis):
			for y_id, y_value in enumerate(self.y_axis):
				run = self['run'].copy()
				run[self['x_axis_type']] = x_value
				run[self['y_axis_type']] = y_value
				if self.ql_adjustable or self['z_axis_type'] == 'sum_growth_rate_ky2':
					kys = self.reader['ky']
					if self.ky_min:
						kys = [x for x in kys if x >= self.ky_min]
					if self.ky_max:
						kys = [x for x in kys if x <= self.ky_max]
					qls = []
					kys2 = []
					for ky in kys:
						run['ky'] = ky
						if self['z_axis_type'] == 'quasilinear':
							ql = self.reader('ql_norm',run)
						elif self['z_axis_type'] == 'ql_flex':
							ql = self.reader('ql_flex',run)
						elif self['z_axis_type'] == 'heat_flux_tot':
							ql = self.reader('heat_flux',run)
						elif self['z_axis_type'] == 'sum_growth_rate_ky2':
							ql = self.reader('growth_rate_ky2',run)
						if str(ql) not in ['nan','inf','-inf','None']:
							if self.ql_scale is not None:
								i = self.reader['ky'].index(ky)
								ql = ql*self.ql_scale[i]
							qls.append(ql)
							kys2.append(ky)
					z[x_id][y_id] = trapz(qls,kys2)
				else:
					z[x_id][y_id] = self.reader(self['z_axis_type'],run)
					
				if self.options.get_status()[6] and irun_id:
					idata = self.reader.data['ideal'][irun_id]
					bp = abs(array(idata['beta_prime']) - run['beta_prime']).argmin()
					sh = abs(array(idata['shear']) - run['shear']).argmin()
					if idata['stabilities'][sh][bp] == 1:
						z[x_id][y_id] = self['ibm_val']
		z = transpose(z)
		self.z_axis = z
		self._z_max = amax(abs(array(z)[isfinite(z)]))
	
	def draw_fig(self, val = None):
		handles = []
		for key, sli in self.sliders.sliders.items():
			dim = self.sliders.settings[key]['dimension_type']
			if dim in self.dims:
				self.settings['run'][dim] = self.reader.dimensions[dim].values[sli.val]
				handles.append(Line2D([0,1],[0.5,0.5],color='k',label=f"{self.reader.dimensions[dim].axis_label} = {self.settings['run'][dim]}",visible = False))
		
		if 'psin' in self['run']:
			psiN = self['run']['psin']
		else:
			psiN = self.reader.single_parameters['psin'].values[0]
		
		if not self['alpha']:
			x_axis = list(self.x_axis)
			x_val = abs(self.reader.data['equilibrium'][psiN][self['x_axis_type']])
		else:
			x_axis = self.reader.data['_alpha'][psiN]
			x_val = abs(self.reader.data['equilibrium'][psiN]['alpha'])
				
		y_axis = list(self.y_axis)
		y_val = self.reader.data['equilibrium'][psiN][self['y_axis_type']]
		
		self.ax.cla()
		self.ax.set_facecolor('grey')
		self.ax.set_ylabel(self._y_axis_label,fontsize=self['fontsizes']['axis'])
		self.ax.set_xlabel(self._x_axis_label,fontsize=self['fontsizes']['axis'])
		
		status = self.options.get_status()
		self.settings['options'] = status
		
		if self['z_slider']['max']:
			z_max = self._sliders['z_slider'].val * self['z_slider']['max']/100
		elif status[2]:
			z_max = self._sliders['z_slider'].val * self._z_max/100
		else:
			try:
				z_max = self._sliders['z_slider'].val * self._z_max/100
				if z_max < 10e-10:
					z_max = 10e-10
			except:
				z_max = 1
		
		norm = Normalize(vmin=0,vmax=z_max)	
		self.settings['z_slider']['scale'] = self._sliders['z_slider'].val
		self.cbar.update_normal(ScalarMappable(norm = norm, cmap = self.cmap))
		self.cbar.set_label(r"$Q_{tot}$",fontsize=self['fontsizes']['axis'])
		if self['contour']['type'] == 1:
			self.ax.contourf(x_axis, y_axis, self.z_axis, cmap = self.cmap, norm = norm)
		else:
			self.ax.pcolormesh(x_axis, y_axis, self.z_axis, cmap = self.cmap, norm=norm)
			if len(self['highlights']) > 0:
				mask = full((len(self.reader.dimensions[self['x_axis_type']]),len(self.reader.dimensions[self['y_axis_type']])),False)
				for r in self['highlights']:
					mask[self.x_axis.index(r[self['x_axis_type']])][self.y_axis.index(r[self['y_axis_type']])] = True
				mask = mask.transpose()
				edgecolors = where(mask.revel(),'blue','none')
				self.ax.pcolormesh(x_axis,y_axis,zeros_like(self.z_axis), facecolor='none', edgecolors=edgecolors,linewidth = 1.5)
				
			
		if status[5]:
			grid = RegularGridInterpolator([x_axis,y_axis],transpose(self.z_axis))
			if min(x_axis) > x_val or max(x_axis) < x_val or min(y_axis) > y_val or max(y_axis) < y_val:
				print("ERRROR: eqbm point outside scan range")
			else:
				eqbm_val = grid((x_val,y_val))
				cont_val = eqbm_val if self['contour']['value'] in ['eqbm','EQBM','equilibrium'] else self['contour']['value']
				self.ax.contourf(x_axis, y_axis, self.z_axis, [cont_val-(cont_val*self['contour']['margin'])/100,cont_val+(cont_val*self['contour']['margin'])/100], colors = (self['contour']['colour']))
				handles.append(Line2D([0,1],[0.5,0.5],color=self['contour']['colour'],label=r"$Q_{tot}$"+f" = {cont_val:.2f}",visible = True))
			
		if status[0]:
			xticks = [x+dx/2 for dx,x in zip(diff(x_axis),x_axis)]
			yticks = [y+dy/2 for dy,y in zip(diff(y_axis),y_axis)]
			self.ax.set_xticks(xticks, minor=True)
			self.ax.set_yticks(yticks, minor=True)
			
			self.ax.set_xticks(x_axis, minor=False)
			self.ax.set_yticks(y_axis, minor=False)
			
			self.ax.set_xticklabels([])
			self.ax.set_yticklabels([])
			xlabels = [str(i) for i in range(len(x_axis))]
			ylabels = [str(i) for i in range(len(y_axis))]
			self.ax.set_xticklabels(xlabels,minor=False)
			self.ax.set_yticklabels(ylabels,minor=False)
			
			self.ax.grid(which="minor",color='k')
		
		if status[1]:
			self.ax.set_xlim(amin(self.x_axis),amax(self.x_axis))
			self.ax.set_ylim(amin(self.y_axis),amax(self.y_axis))

		if status[3]:
			self.ax.plot(x_val,y_val,'kx',markersize=self['marker']['size'],markeredgewidth=self['marker']['width'])
			eqbm_pos = f"{x_val:.2f},{y_val:.2f}"
			if status[5]:
				eqbm_pos += f",{eqbm_val:.2f}"
			if self['eqbm_style'] in ["point",2,"point numless",4]:
				self.ax.annotate("Eqbm",(x_val,y_val),textcoords = "offset points",xytext = (0,7), ha = "center")
			if self['eqbm_style'] in ["split",1,"point",2]:
				self.ax.annotate(eqbm_pos,(x_val,y_val),textcoords = "offset points",xytext = (0,-13), ha = "center")
			if self['eqbm_style'] in ["title",0]:
				handles.append(Line2D([0.5],[0.5],marker='x',color='k',label=f"Equillibrium ({eqbm_pos})",linewidth=0))
			if self['eqbm_style'] in ["split",1,"title numless",3]:
				handles.append(Line2D([0.5],[0.5],marker='x',color='k',label="Equillibrium",linewidth=0))
		
		if status[4]:
			if 'theta0' in self['run']:
				theta0 = self['run']['theta0']
			else:
				theta0 = list(self.reader.data['_ideal_keys']['theta0'].keys())[0]
			run_id = self.reader.get_run_id(run={'psin': psiN,'theta0': theta0}, keys='_ideal_keys')
			if run_id is not None:
				idata = self.reader.data['ideal'][run_id]
				x_axis_type = self['x_axis_type'] if not self['alpha'] else 'alpha'
				self.ax.contourf(idata[x_axis_type], idata[self['y_axis_type']], idata['stabilities'], [0.01,0.99], colors = ('k'))
				handles.append(Line2D([0,1],[0.5,0.5],color='k',label="Ideal Boundary"))	
			else:
				self.ax.text(0.5,0.5,"No Ideal Data",ha='center',va='center',transform=self.ax.transAxes,color='k')

		if len(handles) > 0:
			self.ax.legend(ncol = len(handles), handles = handles, bbox_to_anchor= (0.5,0.98),loc = "lower center", fontsize = self['fontsizes']['title'], frameon = False)
			self.ax.legend_.set_visible(self['visible']['title'])

		self.fig.canvas.draw_idle()
