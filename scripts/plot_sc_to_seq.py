import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import argparse
import string
try:
	from scripts.utils import plot_style, split_pad_col, numeric_from_datetime, datetime_from_numeric, import_config
except:
	from utils import plot_style, split_pad_col, numeric_from_datetime, datetime_from_numeric, import_config



def fmt_diff(a):
	if (type(a) == np.ndarray) | (type(a) == list):
		return(a)
	else:
		return(np.array([a]))



def run():
	parser = argparse.ArgumentParser()
	parser.add_argument('--distDat')
	parser.add_argument('--periodDat')
	parser.add_argument('--config', default='config/config.csv')
	args = parser.parse_args()
	#args.distDat = 'output/genetic_linkage/prox4.0_donor-noacute_recipient-exclusivelymonogamous_RCCSdata_R001_R019_all_copies_merged_p_d_dist.tsv'
	#args.periodDat = 'data/not_shared/prox4.0_donor-noacute_recipient-exclusivelymonogamous_RCCSdata_R001_R019_all_copies_merged_p_d.tsv'
	# read in distance distance data, which includes sequence collection dates
	# subset to just those with data in at least 1 segment
	config = import_config(args.config)
	dist_dat = pd.read_csv(args.distDat, sep='\t').\
		query('~gp41_linked.isnull() | ~p24_linked.isnull()')
	# add consensus linkage
	dist_dat['linked'] = dist_dat.gp41_linked.fillna(False) | dist_dat.p24_linked.fillna(False)
	# add numeric date columns
	for col in ['p24DonorDate', 'p24RecipientDate', 'gp41DonorDate', 'gp41RecipientDate']:
		dist_dat[col+'_numeric'] = [np.array([numeric_from_datetime(pd.to_datetime(j)) for j in i.split(';')]) if type(i) == str else np.nan for i in dist_dat[col]] 

	# reads in period data
	# add split copies column to identify LLV couples
	# get date of first HIV+ 
	p_d = pd.read_csv(args.periodDat, sep='\t')
	p_d[['copies1', 'copies2']] = split_pad_col(p_d.donor_copies)
	# add llv identifier
	p_d['llv'] = ((p_d.copies1 > 200) & (p_d.copies1 < 1000)) | ((p_d.copies2 > 200) & (p_d.copies2 < 1000))
	p_d['first_finalhivP_dateRecipient'] = \
		[numeric_from_datetime(i) if type(i) == pd.Timestamp else np.nan for i in pd.to_datetime(p_d['first_finalhivP_dateRecipient'])]

	# down-select columns and merge
	fmt_dat = \
		dist_dat[
				['study_idDonor', 'study_idRecipient', 'linked', 'p24_linked', 'gp41_linked',
					'p24DonorDate_numeric', 'p24RecipientDate_numeric', 
					'gp41DonorDate_numeric', 'gp41RecipientDate_numeric']].\
			merge(
				p_d.query('conversion == True')
					[['study_idDonor', 'study_idRecipient', 'llv', 'first_finalhivP_dateRecipient']],
				how='left',
				on=['study_idDonor', 'study_idRecipient']).\
		assign(p24_linked = lambda k: k.p24_linked.fillna(False),
			gp41_linked = lambda k: k.gp41_linked.fillna(False))

	# for each row, get minimal distance between p24 and gp41 sampling times adn first seroconversion
	for col in ['p24DonorDate_numeric', 'p24RecipientDate_numeric', 'gp41DonorDate_numeric', 'gp41RecipientDate_numeric']:
		fmt_dat[col+'_min'] = [fmt_diff(i[col] - i['first_finalhivP_dateRecipient'])[np.argmin(np.abs((i[col] - i['first_finalhivP_dateRecipient'])))] 
			for idx, i in fmt_dat.iterrows()]


	y_min = np.nanmin(fmt_dat[['p24RecipientDate_numeric_min', 'gp41RecipientDate_numeric_min']].values)
	y_max = np.nanmax(fmt_dat[['p24RecipientDate_numeric_min', 'gp41RecipientDate_numeric_min']].values)
	y_min -= 0.025*(y_max - y_min)
	y_max += 0.025*(y_max - y_min)

	x_min = np.nanmin(fmt_dat[['p24DonorDate_numeric_min', 'gp41DonorDate_numeric_min']].values)
	x_max = np.nanmax(fmt_dat[['p24DonorDate_numeric_min', 'gp41DonorDate_numeric_min']].values)
	x_min -= 0.025*(y_max - y_min)
	x_max += 0.025*(y_max - y_min)


	plot_style()
	# will automatically drop combinations missing data for at least one individual
	# because their date_numeri_min column will be nan
	fig, axs = plt.subplots(1, 2, figsize=(6.4*2, 4.8), constrained_layout=True)
	for rdx, region in enumerate(['p24', 'gp41']):
		axs[rdx].scatter(
			fmt_dat.query(f"(llv == False) & ({region}_linked == False)")[f'{region}DonorDate_numeric_min'],
				fmt_dat.query(f"(llv == False) & ({region}_linked == False)")[f'{region}RecipientDate_numeric_min'],
			marker=r'$\times$',
			s=100,
			color='#333333',
			label='non-LLV, unlinked', zorder=2)
		axs[rdx].scatter(
			fmt_dat.query(f"(llv == False) & ({region}_linked == True)")[f'{region}DonorDate_numeric_min'],
				fmt_dat.query(f"(llv == False) & ({region}_linked == True)")[f'{region}RecipientDate_numeric_min'],
			marker=r'$\checkmark$',
			s=100,
			color='#333333',
			label='non-LLV, linked', zorder=3)
		axs[rdx].scatter(
			fmt_dat.query(f"(llv == True) & ({region}_linked == False)")[f'{region}DonorDate_numeric_min'],
				fmt_dat.query(f"(llv == True) & ({region}_linked == False)")[f'{region}RecipientDate_numeric_min'],
			s=100,
			marker=r'$\times$',
			color=config['color_seroconversion_200_1000_copies'],
			label='LLV, unlinked', zorder=4)
		axs[rdx].scatter(
			fmt_dat.query(f"(llv == True) & ({region}_linked == True)")[f'{region}DonorDate_numeric_min'],
				fmt_dat.query(f"(llv == True) & ({region}_linked == True)")[f'{region}RecipientDate_numeric_min'],
			s=100,
			marker=r'$\checkmark$',
			color=config['color_seroconversion_200_1000_copies'],
			label='LLV, linked', zorder=5)
		axs[rdx].set_title(region)
		axs[rdx].set_xlim(x_min, x_max)
		axs[rdx].set_ylim(y_min, y_max)
		axs[rdx].grid(axis='both', color='#eaeaea', zorder=1)
		axs[rdx].set_xlabel('years from seroconversion\nto index sampling')
		axs[rdx].set_ylabel('years from seroconversion\nto partner sampling')



	axs[0].legend(frameon=True, loc='upper left', fontsize=10)
	for adx,ax in enumerate(axs):
		ax.text(-0.16, 1.05, list(string.ascii_uppercase)[adx], transform=ax.transAxes, 
			fontsize=12, fontweight='bold', va='top', ha='left')



	fig.savefig('figures/pdf/sc_to_seq.pdf')
	fig.savefig('figures/eps/sc_to_seq.eps')
	plt.close()





if __name__ == "__main__":
    run()

