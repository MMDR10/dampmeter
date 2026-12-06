#!/usr/bin/env python3
"""口徑審計器 v0.1 — caliber_audit.py：時間序列採樣口徑 × 記憶時標審計
用途：入一條時間序列（CSV 單欄數值，或 --dt/--tau 直接審計），報告
  1) 記憶時標 τ（ACF e-fold）
  2) 呢個口徑嘅讀數有冇 aliasing 脹幅風險（採樣率 vs 記憶）
  3) 常見口徑（日/週/月）嘅預期脹幅 + 校正回真值
校準來源：GLD 採樣響應曲線（2026-12-05，35 格點 Greenland ERA5 日頻實測）
  inflation(dt) ≈ 1 + 0.41·(dt/τ)^1.22（四點實測誤差 <2%）
用法：
  python3 caliber_audit.py series.csv
  python3 caliber_audit.py --dt 30 --tau 4
"""
import json, sys

COEF_A, COEF_B, COEF_C = 0.41, 1.22, 1.0   # inflation = 1 + a*(dt/tau)^b


def efold(x, maxlag=60):
    import numpy as np
    x = np.asarray(x, float); x = x[np.isfinite(x)]; x = x - x.mean()
    v = float(x @ x)
    if v <= 0: return float('nan')
    ac = np.array([1.0] + [float(x[:-L] @ x[L:] / v) for L in range(1, maxlag + 1)])
    for i in range(1, len(ac)):
        if ac[i] < 1 / np.e:
            return i - 1 + (ac[i - 1] - 1 / np.e) / (ac[i - 1] - ac[i])
    return float('nan')


def inflation(dt, tau):
    return 1.0 + COEF_A * (dt / tau) ** COEF_B


def audit(dt, tau, n=None):
    r = dt / tau
    out = dict(dt_days=dt, tau_memory_days=round(tau, 2), n=n,
               dt_over_tau=round(r, 2), inflation_monthly=round(inflation(30.4, tau), 2),
               inflation_weekly=round(inflation(7, tau), 2))
    if r >= 1:
        out['risk'] = 'HIGH — 採樣間隔 ≥ 記憶時標，讀數嚴重脹幅（月頻讀數可達真值 ~{:.1f}×），唔可信'.format(inflation(30.4, tau))
        out['advice'] = '用更密採樣（dt ≤ τ/3），或者用 inflation 校正（帶大誤差棒）'
    elif r >= 1 / 3:
        out['risk'] = 'MEDIUM — 有脹幅（~{:.2f}×）'.format(inflation(dt, tau))
        out['advice'] = '可用，但報告 τ 時要標明口徑並校正'
    else:
        out['risk'] = 'LOW — 口徑安全'
        out['advice'] = '照用'
    return out


def main():
    import numpy as np
    args = sys.argv[1:]
    if args and args[0] == '--dt':
        dt, tau = float(args[1]), float(args[3])
        res = audit(dt, tau)
    else:
        import pandas as pd
        df = pd.read_csv(args[0])
        col = df.select_dtypes('number').iloc[:, 0].to_numpy()
        dt = float(args[1]) if len(args) > 1 else 1.0
        tau = efold(col)
        res = audit(dt, tau, n=int(np.isfinite(col).sum()))
        res['series'] = args[0]
    print(json.dumps(res, indent=1, ensure_ascii=False))
    json.dump(res, open('output/caliber_audit_last.json', 'w'), indent=1, ensure_ascii=False)


if __name__ == '__main__':
    main()
