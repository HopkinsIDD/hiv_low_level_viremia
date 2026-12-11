import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import norm
try:
	from scripts.utils import plot_style
except:
	from utils import plot_style


plot_style()
pi = 0.04
mu_0 = 4.11
sigma_0 = 0.52

theta_untx = 0.57
mu_untx = 2.69
sigma_untx = 0.87

theta_tx = 0.89
mu_tx = 3.4
sigma_tx = 1.15

v_supr_max = np.log10(40)
lod = np.log10(150)

v_max = 7
v = np.linspace(0,7,1000)


cols = {
	'pt_bd': '#7fbbeb',
	'pt_ad': '#0077D8',
	
	'init_untx_supr': '#b6ded6',
	'init_untx_bd': '#507870',

	'untx_supr': '#66b7a3',
	'untx_bd': '#008767',
	'untx_ad': '#00513d',

	'tx_supr': '#c4bbcf',
	'tx_bd': '#9e8fb0',
	'tx_ad': '#5e5569'
}


fig, axs = plt.subplots(2, 4, figsize=(6.4*2, 4.8*2), constrained_layout=True, sharey=True)
#### GENERATIVE MODELS #####
# Pre-treatment
axs[0,0].text(-3, 0.5, 'generative\nmodel', ha='center', va='center', rotation=90, size=18)
axs[0,0].set_title('pre-treatment')
axs[0,0].set_xlabel(r'$(v^* | \text{ART} = 0)$')
axs[0,0].fill_between(
	v,
	0,
	norm.pdf(v, loc=mu_0, scale=sigma_0),
	color=cols['pt_ad'],
	zorder=3,
	alpha=0.75)
axs[0,0].plot(
	v, 
	norm.pdf(v, loc=mu_0, scale=sigma_0),
	color=cols['pt_ad'],
	zorder=4)

# Unreported treatment initiation
# Unreported treatment
axs[0,1].set_title('unreported treatment\ninitiation')
axs[0,1].set_xlabel(r'$(v^* | \text{init-unART} = 1)$')
axs[0,1].fill_between(
	[0, v_supr_max],
	0,
	1/v_supr_max,
	color=cols['init_untx_supr'],
	linewidth=0,
	zorder=3,
	alpha=0.75)
axs[0,1].plot(
	[0, v_supr_max, v_supr_max], 
	[1/v_supr_max, 1/v_supr_max, 0],
	color=cols['init_untx_supr'],
	zorder=4)

# Unreported treatment
axs[0,2].set_title('unreported treatment')
axs[0,2].set_xlabel(r'$(v^* | \text{unART} = 1)$')
normalization_untx = (1 - norm.cdf(lod, loc=mu_untx, scale=sigma_untx))
axs[0,2].fill_between(
	[0, v_supr_max],
	0,
	theta_untx/v_supr_max,
	color=cols['untx_supr'],
	linewidth=0,
	zorder=3,
	alpha=0.75)
axs[0,2].plot(
	[0, v_supr_max, v_supr_max], 
	[theta_untx/v_supr_max, theta_untx/v_supr_max, 
		(1 - theta_untx) * norm.pdf(v[v > v_supr_max][0], loc=mu_untx, scale=sigma_untx) / \
			normalization_untx],
	color=cols['untx_supr'],
	zorder=4)
axs[0,2].fill_between(
	v[(v > v_supr_max)],
	0,
	(1 - theta_untx) * norm.pdf(v[(v > v_supr_max)], loc=mu_untx, scale=sigma_untx) / normalization_untx,
	color=cols['untx_ad'],
	linewidth=0,
	zorder=3,
	alpha=0.75)
axs[0,2].plot(
	v[(v > v_supr_max)], 
	(1 - theta_untx) * norm.pdf(v[(v > v_supr_max)], loc=mu_untx, scale=sigma_untx) / normalization_untx,
	color=cols['untx_ad'],
	zorder=4)
'''
axs[0,2].text(
	v_supr_max/2,
	0.9,
	r'$\theta_{unART}$',
	ha='center',
	size=18)
axs[0,2].text(
	v_supr_max + (7-v_supr_max)/2,
	0.9,
	r'$1 - \theta_{unART}$',
	ha='center',
	size=18)
'''
# reported treatment
axs[0,3].set_title('reported treatment')
axs[0,3].set_xlabel(r'$(v^* | \text{ART} = 1)$')
normalization_tx = norm.pdf(v[v > lod][0], loc=mu_tx, scale=sigma_tx) 
axs[0,3].fill_between(
	[0, v_supr_max],
	0,
	theta_tx/v_supr_max,
	color=cols['tx_supr'],
	linewidth=0,
	zorder=3,
	alpha=0.75)
axs[0,3].plot(
	[0, v_supr_max, v_supr_max], 
	[theta_tx/v_supr_max, theta_tx/v_supr_max, 
		(1 - theta_tx) * norm.pdf(v[v > v_supr_max][0], loc=mu_tx, scale=sigma_tx) / \
			normalization_tx],
	color=cols['tx_supr'],
	zorder=4)
axs[0,3].fill_between(
	v[(v > v_supr_max)],
	0,
	(1 - theta_tx) * norm.pdf(v[(v > v_supr_max)], loc=mu_tx, scale=sigma_tx) / normalization_tx,
	color=cols['tx_ad'],
	linewidth=0,
	zorder=3,
	alpha=0.75)
axs[0,3].plot(
	v[(v > v_supr_max)], 
	(1 - theta_tx) * norm.pdf(v[(v > v_supr_max)], loc=mu_tx, scale=sigma_tx) / normalization_tx,
	color=cols['tx_ad'],
	zorder=4)
'''
axs[0,3].text(
	v_supr_max/2,
	0.9,
	r'$\theta_{ART}$',
	ha='center',
	size=18)
axs[0,3].text(
	v_supr_max + (7-v_supr_max)/2,
	0.9,
	r'$1 - \theta_{ART}$',
	ha='center',
	size=18)
'''

for ax in [axs[0,1], axs[0,2], axs[0,3]]:
	ax.axvline(v_supr_max, color='#333333', ls='--', zorder=5)
	ax.text(v_supr_max*1.075, 0.975, r'$v^{\text{ART-SuprTN}}_\text{max}$', ha='left',va='top',
		size=14, color='#333333')



#### Observation MODELS #####
# Pre-treatment
axs[1,0].text(-3, 0.5, 'observation\nmodel', ha='center', va='center', rotation=90, size=18)
#axs[1,0].set_title('pre-treatment')
axs[1,0].set_xlabel(r'$(v | \text{ART} = 0)$')
axs[1,0].fill_between(
	[0, lod],
	[norm.cdf(lod, loc=mu_0, scale=sigma_0)+pi]*2,
	color=cols['pt_bd'],
	zorder=3,
	alpha=0.75)
axs[1,0].plot(
	[0, lod, lod],
	[norm.cdf(lod, loc=mu_0, scale=sigma_0)+pi]*2 + [(1-pi)*norm.pdf(lod, loc=mu_0, scale=sigma_0)],
	color=cols['pt_bd'],
	zorder=4)
axs[1,0].fill_between(
	v[v > lod],
	0,
	(1-pi) * norm.pdf(v[v > lod], loc=mu_0, scale=sigma_0),
	color=cols['pt_ad'],
	zorder=3,
	alpha=0.75)
axs[1,0].plot(
	v[v > lod], 
	(1-pi) * norm.pdf(v[v > lod], loc=mu_0, scale=sigma_0),
	color=cols['pt_ad'],
	zorder=4)

# Unreported treatment initiation
# Unreported treatment
#axs[1,1].set_title('unreported treatment\ninitiation')
axs[1,1].set_xlabel(r'$(v| \text{init-unART} = 1)$')
axs[1,1].fill_between(
	[0, lod],
	0,
	1/lod,
	color=cols['init_untx_bd'],
	linewidth=0,
	zorder=3,
	alpha=0.75)
axs[1,1].plot(
	[0, lod, lod], 
	[1/lod, 1/lod, 0],
	color=cols['init_untx_bd'],
	zorder=4)

# Unreported treatment
axs[1,2].set_xlabel(r'$(v | \text{unART} = 1)$')
normalization_untx = (1 - norm.cdf(lod, loc=mu_untx, scale=sigma_untx))
non_supr_bd_untx = (1-theta_untx) * norm.cdf(lod, loc=mu_untx, scale=sigma_untx) - norm.cdf(v_supr_max, loc=mu_untx, scale=sigma_untx)
axs[1,2].fill_between(
	[0, lod],
	0,
	(theta_untx + non_supr_bd_untx)/v_supr_max,
	color=cols['untx_bd'],
	linewidth=0,
	zorder=3,
	alpha=0.75)
axs[1,2].plot(
	[0, lod, lod], 
	[(theta_untx + non_supr_bd_untx)/v_supr_max, (theta_untx + non_supr_bd_untx)/v_supr_max, 
		(1 - theta_untx) * norm.pdf(lod, loc=mu_untx, scale=sigma_untx) / \
			normalization_untx],
	color=cols['untx_bd'],
	zorder=4)
axs[1,2].fill_between(
	v[(v > lod)],
	0,
	(1 - theta_untx) * norm.pdf(v[(v > lod)], loc=mu_untx, scale=sigma_untx) / normalization_untx,
	color=cols['untx_ad'],
	linewidth=0,
	zorder=3,
	alpha=0.75)
axs[1,2].plot(
	v[(v > lod)], 
	(1 - theta_untx) * norm.pdf(v[(v > lod)], loc=mu_untx, scale=sigma_untx) / normalization_untx,
	color=cols['untx_ad'],
	zorder=4)
'''
axs[1,2].text(
	v_supr_max/2,
	0.9,
	r'$\theta_{unART}$',
	ha='center',
	size=18)
axs[1,2].text(
	v_supr_max + (7-v_supr_max)/2,
	0.9,
	r'$1 - \theta_{unART}$',
	ha='center',
	size=18)
'''
# reported treatment
#axs[1,3].set_title('reported treatment')
axs[1,3].set_xlabel(r'$(v | \text{ART} = 1)$')
normalization_tx = norm.pdf(v[v > lod][0], loc=mu_tx, scale=sigma_tx) 
non_supr_bd_tx = (1-theta_tx) * norm.cdf(lod, loc=mu_tx, scale=sigma_tx) - norm.cdf(v_supr_max, loc=mu_tx, scale=sigma_tx)
axs[1,3].fill_between(
	[0, lod],
	0,
	(theta_tx+non_supr_bd_tx)/v_supr_max,
	color=cols['tx_bd'],
	linewidth=0,
	zorder=3,
	alpha=0.75)
axs[1,3].plot(
	[0, lod, lod], 
	[(theta_tx+non_supr_bd_tx)/v_supr_max, (theta_tx+non_supr_bd_tx)/v_supr_max, 
		(1 - theta_tx) * norm.pdf(lod, loc=mu_tx, scale=sigma_tx) / \
			normalization_tx],
	color=cols['tx_bd'],
	zorder=4)
axs[1,3].fill_between(
	v[(v > lod)],
	0,
	(1 - theta_tx) * norm.pdf(v[(v > lod)], loc=mu_tx, scale=sigma_tx) / normalization_tx,
	color=cols['tx_ad'],
	linewidth=0,
	zorder=3,
	alpha=0.75)
axs[1,3].plot(
	v[(v > lod)], 
	(1 - theta_tx) * norm.pdf(v[(v > lod)], loc=mu_tx, scale=sigma_tx) / normalization_tx,
	color=cols['tx_ad'],
	zorder=4)
'''
axs[1,3].text(
	v_supr_max/2,
	0.9,
	r'$\theta_\text{ART} +$',
	ha='center',
	va='bottom',
	size=12)
axs[1,3].text(
	v_supr_max/2,
	0.9,
	r'$(1-\theta_\text{ART})\int_{v^\text{ART-SuprTN}_\text{max}}^\text{LLOD}N(\mu_\text{unART}, \sigma_\text{unART})$',
	ha='center',
	va='top',
	size=12)


axs[1,3].text(
	v_supr_max + (7-v_supr_max)/2,
	0.9,
	r'$1 - \theta_\text{ART}$',
	ha='center',
	size=18)
'''

for ax in [axs[1,0], axs[1,1], axs[1,2], axs[1,3]]:
	ax.axvline(lod, color='#333333', ls=':', zorder=5)
	ax.text(lod*1.075, 0.975, r'$LLOD$', ha='left', va='top',
		size=14, color='#333333', zorder=10)


for ax in axs.flatten():
	ax.set_xlim(v[0], v[-1])


axs[0,0].set_ylim(0, 1)
axs[0,0].set_ylabel('\n\ndensity')
axs[1,0].set_ylabel('\n\ndensity')
fig.savefig('test.pdf')
plt.close()






