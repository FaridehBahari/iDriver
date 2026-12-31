import pickle
import os
import xgboost as xgb
import numpy as np
import pandas as pd
import shutil
import configparser
from sklearn.model_selection import train_test_split
from simulation_settings import load_sim_settings
from readFtrs_Rspns import split_by_element, load_regulatory_elems
from simulation_settings import config_get
from scipy.stats import spearmanr
from performance.assessModels import assess_model
from sklearn.metrics import mean_squared_error
from models.GBM_functions import run_gbm, predict_gbm
from inference.infer import get_pred_path, dispersion_test, burden_test, bh_fdr
from readFtrs_Rspns import read_response
from scipy.stats import binom_test, nbinom #DeprecationWarning: 'binom_test' is deprecated in favour of 'binomtest' from version 1.7.0 and will be removed in Scipy 1.12.0.

sim_file='../../iDriver/extdata/procInput/BMRs/observed/rmHyperMutated/Pancan-no-skin-melanoma-lymph/GBM/sim_setting_iDriver2026_Pancan-no-skin-melanoma-lymph.ini'
# sim_file='../../iDriver/extdata/procInput/BMRs/observed/rmHyperMutated/Pancan-no-skin-melanoma-lymph/eMET/sim_setting_finetuning_iDriver2026_Pancan-no-skin-melanoma-lymph.ini'
# sim_file='../../iDriver/extdata/procInput/BMRs/observed/DP/rmHyperMutated/Pancan-no-skin-melanoma-lymph/GBM/sim_setting_DP_Pancan-no-skin-melanoma-lymph.ini'
sim_setting = load_sim_settings(sim_file)

save_name = list(sim_setting['models'].keys())[0]
# sim_params = sim_setting['models'][save_name]
# predict_func = sim_params['predict_func']
base_dir = sim_setting['base_dir']
directory_path = f'{base_dir}/{save_name}/'

path_obs = sim_setting['path_Y_test']
path_pred = get_pred_path(directory_path, save_name)
print(path_pred)

Y_obs = read_response(path_obs)
Y_pred = pd.read_csv(path_pred, sep = "\t", header=0, index_col='binID',
                     usecols=['binID', 'predRate'])

Y_idriver=pd.read_csv('../../iDriver/extdata/output/observed/pooled/betaRhoPancan_lengthCat_quartilesElemType/observed_Pancan-no-skin-melanoma-lymph.tsv',
                      sep = "\t", header=0, index_col='PCAWG_ID')


included = Y_idriver.index

Y = Y_pred.loc[(Y_pred.index).isin(included)]
Yobs= Y_obs.loc[(Y_obs.index).isin(included)]

# merge the data frames based on their indexes using merge()
y = pd.merge(Yobs, Y, left_index=True,
                       right_index=True, how='inner')
# Exclude rows where the index contains the 'lncrna' pattern
y = y[~y.index.str.contains('lncrna', case=False, na=False)]
#y['predRate'].isna().sum()
y['nPred'] = (y.predRate*y.length*y.N)  
use_gmean = True
count = np.sqrt(y.nMut * y.nSample) if use_gmean else y.nMut
offset = y.length * y.N + 1
#test_method = 'negative_binomial'
s = 1
pval_dispersion, theta = dispersion_test(y.nPred, y.nMut, k=100)
# y['raw_p_nBinom'] = burden_test(count, y.nPred, offset, 'negative_binomial',
#                          pval_dispersion, theta, s)
# y['raw_q_nBinom'] = bh_fdr(y.raw_p_nBinom)


y['p_value'] = burden_test(count, y.nPred, offset, 'binomial',
                         pval_dispersion, theta, s)
y['fdr'] = bh_fdr(y.p_value)


inference_dir = f'{base_dir}/{save_name}/inference/'
os.makedirs(inference_dir, exist_ok= True)
y.to_csv(f'{inference_dir + save_name}_inference.tsv',
                  sep='\t')
print('****************')




####################################### Functional adjustment ###################################
fs_path = '../../iDriver/extdata/procInput/meanCADD_pancanStar.tsv'
fs_cut=0.01
test_method='binomial'
score='CADD'
use_gmean=True

# path_pretrained_model = '../../iDriver/extdata/procInput/BMRs/observed/DP/rmHyperMutated/Pancan-no-skin-melanoma-lymph/GBM/GBM_model.pkl'
path_pretrained_model = '../../iDriver/extdata/procInput/BMRs/observed/rmHyperMutated/Pancan-no-skin-melanoma-lymph/GBM/GBM_model.pkl'
with open(path_pretrained_model, 'rb') as file:
    model = pickle.load(file)


# y=pd.read_csv('../../iDriver/extdata/procInput/BMRs/observed/DP/rmHyperMutated/Pancan-no-skin-melanoma-lymph/GBM/inference/GBM_inference.tsv',
y=pd.read_csv('../../iDriver/extdata/procInput/BMRs/observed/rmHyperMutated/Pancan-no-skin-melanoma-lymph/GBM/inference/GBM_inference.tsv',
              sep='\t', header=0, index_col='binID')

fs = pd.read_csv(fs_path, sep='\t', header=0, index_col='PCAWG_ID')
fs.index.name = 'binID'
y = y.join(fs)
avg_weight = np.zeros(y.shape[0])
cutoff=fs_cut

threshold = -10*np.log10(float(cutoff))  # convert to phred-scale
# Calculate weight for near-significant elements
y['weight'] = y['mean_phred_cadds'] / threshold
# set 1 to the rest
y.loc[y.fdr>.25, 'weight'] = 1

y['weight'].fillna(1, inplace=True)
# Calculate sqrt(nMut*nSample) * weight for near-significant elements
n_score = score+'_nMut'
y[n_score] = y['weight'] * np.sqrt(y.nMut * y.nSample) if use_gmean else y['weight'] * y.nMut
# Calculate p-values (q-values) for near-significant elements
count = y.loc[y.fdr<=.25, n_score]
offset = y.loc[y.fdr<=.25, 'length'] * y.loc[y.fdr<=.25, 'N'] + 1
p_adj = score+'_p'
y[p_adj] = y.p_value

s=1
pval_dispersion, theta = dispersion_test(y.nPred, y.nMut, k=100)
y.loc[y.fdr<=.25, p_adj] = burden_test(count, y.loc[y.fdr<=.25, 'nPred'], offset, 'binomial',
                         pval_dispersion, theta, s)
q_adj = score+'_q'
y[q_adj] = bh_fdr(y[p_adj])

# y.to_csv('../../iDriver/extdata/procInput/BMRs/observed/DP/rmHyperMutated/Pancan-no-skin-melanoma-lymph/GBM/inference/GBM_inference_adjusted.tsv',
y.to_csv('../../iDriver/extdata/procInput/BMRs/observed/rmHyperMutated/Pancan-no-skin-melanoma-lymph/GBM/inference/GBM_inference_adjusted.tsv',
                  sep='\t')

