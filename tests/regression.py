"""Drive nihongo; comparisons run inside Hajimu before display rounding."""
from pathlib import Path
import subprocess
import sys
import tempfile

root = Path(__file__).resolve().parents[1]
exe = Path(sys.argv[1]).resolve()


def execute(path):
    r = subprocess.run([exe.as_posix(), path.as_posix()], cwd=root, encoding="utf-8",
                       errors="replace", capture_output=True, timeout=30)
    if r.returncode or r.stderr:
        raise RuntimeError((r.stdout[-300:], r.stderr[:800]))
    return r.stdout.splitlines()


assert execute(root / "examples/quickstart.jp") == [
    "3", "5", "[-1.71791, 6.94269, 0.129864]", "[1.03676, 4.96324]",
    "1", "[0.02, 0.04, 0.04, 0.008]"]

source = [f'取り込む "{root.as_posix()}/hajimu_stats.hjp" として S',
          'var x = ベクトル([1,2,3,4,5])', 'var y = [1,2,3]']
checks = []


def verify(expr):
    source.append(f'print({expr})')
    checks.append(expr)


def known(name, args, expected):
    call = f'S["{name}"]({args})'
    if isinstance(expected, list):
        var = f'res{len(checks)}'
        source.append(f'var {var} = {call}')
        for i, value in enumerate(expected):
            if value is not None:
                verify(f'絶対値({var}[{i}]-({value})) < 0.000000001')
    else:
        verify(f'絶対値({call}-({expected})) < 0.000000001')


known("要約統計", "x", [5,3,1.581138830084,1,2,3,4,5])
for dtype in ["f32","f64","i32","i64"]:
    known("mean", f'型変換(x,"{dtype}")', 3)
known("平均", '型変換(ベクトル([0,2]),"bool")', 0.5)
known("variance", "[1000000000001,1000000000002,1000000000003]", 1)
known("mean", "[10000000000000000,1,-10000000000000000]", 0.333333333333)
known("one_sample_t", "[10000000000000000,10000000000000002],10000000000000000", [1,1,0.5])
known("population_variance", "x", 2)
known("stddev", "y", 1)
known("母標準偏差", "[2]", 0)
known("standard_error", "x", 0.70710678118655)
known("median", "[9,3,2,1]", 2.5)
known("四分位範囲", "x", 2)
known("mad", "[1,2,3,4,100]", 1)
known("skewness", "[1,1,2]", 1.732050807569)
known("超過尖度", "x", -1.2)
known("分位点", "[4,2,3,1],0.25", 1.75)
known("quantile", "x,1", 5)
known("zscores", "y", [-1,0,1])
known("順位", "[4,1,1,2]", [4,1.5,1.5,3])
known("covariance", "y,[2,4,6]", 2)
known("pearson", "x,[5,4,3,2,1]", -1)
known("スピアマン", "y,[1,1,2]", 0.866025403784)
known("pearson_test", "y,[1,2,1]", [0,1,1])
known("one_sample_t", "y,0", [3.464101615138,2,0.074179900227])
known("対応あり検定", "[2,4,6],y", [3.464101615138,2,0.074179900227])
known("welch_t", "y,[2,4,6]", [-1.549193338483,2.941176470588,None])
known("welch_t", "y,[2,3,4]", [-1.224744871392,4,0.287864134727])
known("カイ二乗検定", "行列([[10,20],[20,10]])", [6.666666666667,1,0.0098232745075])
known("フィッシャー正確検定", "行列([[1,9],[11,3]])",
      [0.00275945618522,0.00137972809261,0.9999663480953])
known("fisher_exact", "[ベクトル([9,1]),[3,11]]",
      [0.00275945618522,0.9999663480953,0.00137972809261])
known("fisher_exact", "[[0,2],[2,0]]", [0.333333333333,0.166666666667,1])
known("fisher_exact", "[[1,1],[1,1]]", [1,0.833333333333,0.833333333333])
known("符号検定", "x,[0,1,2,3,5]", [4,0,0.125])
known("sign_test", "y,[3,2,1]", [1,1,1])
known("chi_square_gof", "[8,12,10],[10,10,10]", [0.8,2,0.670320046036])
known("一元配置分散分析", "[y,ベクトル([4,5,6]),[7,8,9]]", [27,2,6,0.001])
known("mean_ci", "x,0.95", [1.036756838522,4.963243161478])
known("paired_ci", "[2,4,6],y,0.95", [-0.48413771172,4.48413771172])
known("welch_ci", "y,y,0.95", [-2.266957935528,2.266957935528])
known("wilson_ci", "0,10,0.95", [0,0.277532799863])
known("holm", "[0.01,0.04,0.03,0.002]", [0.03,0.06,0.06,0.008])
known("bonferroni", "[0.8,0.02]", [1,0.04])
known("bh", "[0.2,0.01,0.01]", [0.2,0.015,0.015])
known("bootstrap_mean", "ベクトル([1,3]),0.95,1000,42", [1,3])
known("中央値ブートストラップ", "[7,7,7],0.95,100,0", [7,7])
for name, args, density, cdf, q in [
    ("normal","0,1",0.398942280401,0.5,0),
    ("t","1",0.159154943092,0.75,1),
    ("chi_square","2",0.183939720586,0.632120558829,2),
    ("f","2,2",0.25,0.5,1),
    ("binomial","4,0.5",0.375,0.6875,2),
    ("poisson","1",0.367879441171,0.735758882343,1)]:
    discrete = name in ("binomial","poisson")
    known(name + ("_pmf" if discrete else "_pdf"), f"{q},{args}", density)
    known(name+"_cdf", f"{q},{args}", cdf)
    known(name+"_sf", f"{q},{args}", 1-cdf)
    known(name+"_quantile", f"{0.6 if discrete else cdf},{args}", q)
known("二項分位点","0.5,3,0.5",1)
known("二項確率","5,4,0.5",0)
known("正規分位点","0.975,0,1",1.95996398454)
verify('絶対値(S["正規上側"](9,0,1)*1000000000000000000-0.112858840595) < 0.000000001')

bad = [
    ("fisher_exact","[[1,2,3],[4,5,6]]"), ("fisher_exact","[[0,0],[2,3]]"),
    ("フィッシャー正確検定","[[1.5,1],[2,3]]"), ("fisher_exact","[[1000000,1],[2,3]]"),
    ("sign_test","x,y"), ("符号検定","x,x"),
    ("歪度","[1,1,1]"), ("kurtosis","y"),
    ("平均","[]"), ("mean",'[1,"2"]'), ("variance","[1]"), ("標準化","[1,1]"),
    ("quantile","x,-0.1"), ("pearson","x,y"), ("spearman","y,[1,1,1]"),
    ("paired_t","x,y"), ("paired_t","y,y"), ("welch_t","[2,2],[1,1]"),
    ("chi_square","[[1,2],[3]]"), ("chi_square","[[0,1],[0,2]]"),
    ("chi_square_gof","[1,2],[2,2]"), ("chi_square_gof","[1.5,1.5],[1,2]"),
    ("anova","[[1],[2]]"), ("anova","[[1,1],[2,2]]"),
    ("wilson_ci","5,4,0.95"), ("mean_ci","x,1"), ("bh","[1.01]"),
    ("normal_pdf","1,0,0"), ("t_quantile","0,1"), ("f_cdf","1,-1,3"),
    ("binomial_pmf","1.5,3,0.5"), ("poisson_quantile","0.1,-1"),
    ("bootstrap_mean","x,0.9,99,1"), ("bootstrap_median","x,0.9,100,-1")]
for name, args in bad:
    source.append(f'S["{name}"]({args})')
    verify('S["last_error"]()!=""')
verify('S["エラー情報"]()[0]=="hajimu_stats"')
known("mean","x",3)
verify('S["エラー"]()==""')

with tempfile.TemporaryDirectory(dir=root) as tmp:
    path = Path(tmp)/"stats.jp"
    path.write_text("\n".join(source)+"\n", encoding="utf-8")
    out = execute(path)
    assert len(out)==len(checks), (len(out),len(checks))
    failures = [expr for expr,got in zip(checks,out) if got!="真"]
    assert not failures, failures
print(f"PASS quickstart + {len(checks)} checks including {len(bad)} errors")
