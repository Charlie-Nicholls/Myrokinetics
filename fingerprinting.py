from numpy import array, trapz, nan, log10, floor, append
from copy import copy
from scipy.interpolate import InterpolatedUnivariateSpline

def fingerprint(reader, run = None, run_id = None, doPrint = True):
	if run is None and run_id is None:
		print("ERROR: No run given")
		return
	elif run is None:
		run = reader.get_run_from_id(run_id)
	elif run_id is None:
		run_id = reader.get_run_id(run)
	
	fp = {'magnitude': {'phi': None, 'apar': None, 'bpar': None}, 'parities': {'phi': None, 'apar': None, 'bpar': None}, 'direction': None, 'ky': run['ky']}

	def get_parity(eig):
		fun = reader(eig,run)
		mag = max([abs(x) for x in fun])/max([abs(x) for x in reader('phi',run)])
		theta = reader('theta',run)
		absint = abs(trapz(fun,theta))
		intabs = trapz([abs(x) for x in fun],theta)
		par = 1 - absint/intabs
		return mag, par

	for eig in ['phi','apar','bpar']:
		fp['magnitude'][eig], fp['parities'][eig] = get_parity(eig)

	mf = reader('mode_frequency',run)
	if mf > 0:
		fp['direction'] = 'ion'
	elif mf < 0:
		fp['direction'] = 'e'

	if doPrint:
		print(f"{fp['ky']} & {run['shear']} & {run['beta_prime']} & {mf:.3g} ({fp['direction']}) & {fp['parities']['phi']:.2g} & {fp['magnitude']['apar']:.2g} & {fp['parities']['apar']:.2g} & {fp['magnitude']['bpar']:.2g} & {fp['parities']['bpar']:.2g} & MODE\\\\")
	else:
                return fp
	
	#omegae = -1 * run['ky'] * Te  * fprime

