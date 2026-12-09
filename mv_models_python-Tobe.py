# Multivariate-response comparison: Monthly_Spending (log) and Credit_Score modelled jointly.
# Author: Tobechukwu Kingsley Abor
import numpy as np, pandas as pd, time, json, sys
from sklearn.model_selection import KFold, train_test_split
from sklearn.tree import DecisionTreeRegressor
from sklearn.ensemble import RandomForestRegressor
from sklearn.linear_model import LinearRegression
from sklearn.inspection import permutation_importance
import xgboost as xgb

SEED = 6545
raw = pd.read_excel('/home/claude/run/synthetic_credit_card_customer_behavior_dataset.xlsx')
raw.columns = [c.strip().replace(' ', '_') for c in raw.columns]
raw = raw.rename(columns={'Mobile_App_Login': 'Mobile_App_Logins'})
money = ['Annual_Income', 'Credit_Limit', 'Cash_Advance_Amount', 'Reward_Points_Redeemed']
base = ['Age', 'Gender', 'Occupation', 'Card_Type', 'Annual_Income', 'Credit_Limit', 'Card_Age_Months',
        'Monthly_Transactions', 'EMI_Count', 'International_Transactions', 'Mobile_App_Logins',
        'Payment_Ratio', 'Credit_Utilization', 'Cash_Advance_Amount', 'Reward_Points_Redeemed']
d = raw[base + ['Monthly_Spending', 'Credit_Score']].dropna().copy()
for m in money: d[m] = np.log1p(d[m])
Y = np.column_stack([np.log(d['Monthly_Spending']), d['Credit_Score']])   # log Monthly_Spending, Credit_Score
X = pd.get_dummies(d[base], columns=['Gender', 'Occupation', 'Card_Type'], dtype=float)
names = list(X.columns); X = X.values
Xtr, Xte, Ytr, Yte = train_test_split(X, Y, test_size=0.30, random_state=SEED)
mu, sd = Ytr.mean(0), Ytr.std(0)
Ztr, Zte = (Ytr - mu) / sd, (Yte - mu) / sd          # standardised outcomes: equal weight in joint splitting
print('n', len(d), 'train', len(Xtr), 'test', len(Xte), 'features', len(names), flush=True)
OUT = ['log Monthly_Spending', 'Credit_Score']

def metrics(Ytrue, Ypred):
    r = {}
    for j, o in enumerate(OUT):
        e = Ytrue[:, j] - Ypred[:, j]
        r[o] = dict(RMSE=float(np.sqrt(np.mean(e**2))), MAE=float(np.mean(np.abs(e))),
                    R2=float(1 - np.sum(e**2) / np.sum((Ytrue[:, j] - Ytrue[:, j].mean())**2)))
    zt, zp = (Ytrue - mu) / sd, (Ypred - mu) / sd
    r['pooled_std_RMSE'] = float(np.sqrt(np.mean((zt - zp)**2)))
    return r

# model factories: each returns fit_predict(Xa, Za, Xb) -> predictions in standardised units, shape (n, 2)
def fp_linear(Xa, Za, Xb): return LinearRegression().fit(Xa, Za).predict(Xb)
def make_tree(alpha): return lambda Xa, Za, Xb: DecisionTreeRegressor(min_samples_leaf=20, ccp_alpha=alpha, random_state=SEED).fit(Xa, Za).predict(Xb)
def make_rf(mf): return lambda Xa, Za, Xb: RandomForestRegressor(n_estimators=250, max_features=mf, min_samples_leaf=3, n_jobs=-1, random_state=SEED).fit(Xa, Za).predict(Xb)
def make_xgb(depth, nr, strat):
    def f(Xa, Za, Xb):
        p = dict(max_depth=depth, eta=0.05, subsample=0.8, colsample_bytree=0.8, tree_method='hist',
                 objective='reg:squarederror', seed=SEED, nthread=8, multi_strategy=strat)
        Za2 = Za if Za.ndim > 1 else Za
        b = xgb.train(p, xgb.DMatrix(Xa, label=Za2), num_boost_round=nr)
        out = b.predict(xgb.DMatrix(Xb)); return out.reshape(len(Xb), -1)
    return f

def separate(fn):   # one model per outcome
    def f(Xa, Za, Xb): return np.column_stack([fn(Xa, Za[:, [j]].ravel() if False else Za[:, j], Xb).ravel() for j in range(2)])
    return f
# helper wrappers that accept 1-d targets
def wrap1(fn):
    def f(Xa, z, Xb): return fn(Xa, z, Xb)
    return f

kf = KFold(5, shuffle=True, random_state=SEED)
folds = list(kf.split(Xtr))

def tune_cv(candidates, fitpred, Xa, Za):
    best, bs = None, 1e9
    for c in candidates:
        fn = fitpred(c); s = []
        for a, b in folds[:3]:
            s.append(np.mean((fn(Xa[a], Za[a], Xa[b]) - Za[b])**2))
        m = np.mean(s)
        if m < bs: bs, best = m, c
    return best

t0 = time.time()
# ---- tuning on the training set (joint objective for joint models; per-outcome for separate)
tree_alpha = tune_cv([0, 1e-4, 5e-4, 2e-3], make_tree, Xtr, Ztr)
rf_mf = tune_cv([0.33, 0.5, 0.8], make_rf, Xtr, Ztr)
xgb_cfg = tune_cv([(4, 400), (6, 300)], lambda c: make_xgb(c[0], c[1], 'multi_output_tree'), Xtr, Ztr)
print('tuned joint: tree alpha', tree_alpha, '| rf mtry frac', rf_mf, '| xgb', xgb_cfg, round(time.time() - t0), 's', flush=True)

def sep_wrap(factory_args):
    # build per-outcome model with the same hyper-parameters
    def f(Xa, Za, Xb):
        cols = []
        for j in range(2):
            cols.append(factory_args(Xa, Za[:, j], Xb).reshape(len(Xb)))
        return np.column_stack(cols)
    return f

def one_tree(Xa, z, Xb): return DecisionTreeRegressor(min_samples_leaf=20, ccp_alpha=tree_alpha, random_state=SEED).fit(Xa, z).predict(Xb)
def one_rf(Xa, z, Xb): return RandomForestRegressor(n_estimators=250, max_features=rf_mf, min_samples_leaf=3, n_jobs=-1, random_state=SEED).fit(Xa, z).predict(Xb)
def one_xgb(Xa, z, Xb):
    p = dict(max_depth=xgb_cfg[0], eta=0.05, subsample=0.8, colsample_bytree=0.8, tree_method='hist', objective='reg:squarederror', seed=SEED, nthread=8)
    return xgb.train(p, xgb.DMatrix(Xa, label=z), num_boost_round=xgb_cfg[1]).predict(xgb.DMatrix(Xb))
def one_lin(Xa, z, Xb): return LinearRegression().fit(Xa, z).predict(Xb)

models = {
    'Multivariate linear regression': ('joint', fp_linear),
    'Separate linear (2 models)': ('sep', sep_wrap(one_lin)),
    'Multivariate regression tree': ('joint', make_tree(tree_alpha)),
    'Separate trees (2 models)': ('sep', sep_wrap(one_tree)),
    'Multivariate random forest': ('joint', make_rf(rf_mf)),
    'Separate forests (2 models)': ('sep', sep_wrap(one_rf)),
    'XGBoost multi-output tree': ('joint', make_xgb(xgb_cfg[0], xgb_cfg[1], 'multi_output_tree')),
    'XGBoost one-output-per-tree': ('joint', make_xgb(xgb_cfg[0], xgb_cfg[1], 'one_output_per_tree')),
    'Separate XGBoost (2 models)': ('sep', sep_wrap(one_xgb)),
}
res_cv, res_te, preds = {}, {}, {}
for name, (kind, fn) in models.items():
    t1 = time.time()
    cvm = []
    for a, b in folds:
        pz = fn(Xtr[a], Ztr[a], Xtr[b])
        cvm.append(metrics(Ytr[b], pz * sd + mu))
    res_cv[name] = {o: {k: float(np.mean([m[o][k] for m in cvm])) for k in ('RMSE', 'MAE', 'R2')} for o in OUT}
    res_cv[name]['pooled_std_RMSE'] = float(np.mean([m['pooled_std_RMSE'] for m in cvm]))
    pz = fn(Xtr, Ztr, Xte); preds[name] = pz * sd + mu
    res_te[name] = metrics(Yte, preds[name])
    print(f'{name:34s} test pooled {res_te[name]["pooled_std_RMSE"]:.4f} | spend RMSE {res_te[name][OUT[0]]["RMSE"]:.4f} R2 {res_te[name][OUT[0]]["R2"]:.4f} | score RMSE {res_te[name][OUT[1]]["RMSE"]:.3f} R2 {res_te[name][OUT[1]]["R2"]:.4f} | {round(time.time()-t1)}s', flush=True)

rows = []
for name in models:
    for src, R in (('CV', res_cv), ('Holdout', res_te)):
        r = R[name]
        rows.append(dict(model=name, set=src, pooled_std_RMSE=r['pooled_std_RMSE'],
                         spend_RMSE=r[OUT[0]]['RMSE'], spend_MAE=r[OUT[0]]['MAE'], spend_R2=r[OUT[0]]['R2'],
                         score_RMSE=r[OUT[1]]['RMSE'], score_MAE=r[OUT[1]]['MAE'], score_R2=r[OUT[1]]['R2']))
pd.DataFrame(rows).to_csv('/home/claude/mv/mv_metrics.csv', index=False)
pd.DataFrame({'obs_spend': Yte[:, 0], 'obs_score': Yte[:, 1],
              **{f'{k}_spend': v[:, 0] for k, v in preds.items()}, **{f'{k}_score': v[:, 1] for k, v in preds.items()}}).to_csv('/home/claude/mv/mv_test_preds.csv', index=False)

# ---- importance for the joint forest and joint XGBoost (permutation, pooled standardised error)
rf = RandomForestRegressor(n_estimators=250, max_features=rf_mf, min_samples_leaf=3, n_jobs=-1, random_state=SEED).fit(Xtr, Ztr)
pi = permutation_importance(rf, Xte[:5000], Zte[:5000], n_repeats=5, random_state=SEED, scoring='neg_mean_squared_error', n_jobs=-1)
imp = pd.DataFrame({'variable': names, 'rf_perm': pi.importances_mean})
b = xgb.train(dict(max_depth=xgb_cfg[0], eta=0.05, subsample=0.8, colsample_bytree=0.8, tree_method='hist', objective='reg:squarederror', seed=SEED, nthread=8, multi_strategy='multi_output_tree'),
              xgb.DMatrix(Xtr, label=Ztr, feature_names=names), num_boost_round=xgb_cfg[1])
g = b.get_score(importance_type='total_gain'); imp['xgb_gain'] = [g.get(n, 0.0) for n in names]
# collapse dummies back to the original variable
def orig(n):
    for p in ('Gender', 'Occupation', 'Card_Type'):
        if n.startswith(p + '_'): return p
    return n
imp['variable'] = imp['variable'].map(orig)
imp = imp.groupby('variable', as_index=False).sum()
imp['rf_perm_pct'] = 100 * imp['rf_perm'].clip(lower=0) / imp['rf_perm'].clip(lower=0).sum()
imp['xgb_gain_pct'] = 100 * imp['xgb_gain'] / imp['xgb_gain'].sum()
imp.sort_values('rf_perm_pct', ascending=False).to_csv('/home/claude/mv/mv_importance.csv', index=False)
json.dump(dict(tree_alpha=tree_alpha, rf_mf=rf_mf, xgb=xgb_cfg), open('/home/claude/mv/mv_tuning.json', 'w'))
print(imp.sort_values('rf_perm_pct', ascending=False).head(8).to_string(index=False)); print('done', round(time.time() - t0), 's')
