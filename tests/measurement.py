import pathlib,subprocess,sys,tempfile,math,statistics
runtime=pathlib.Path(sys.argv[1]).resolve()
plugin=pathlib.Path(__file__).resolve().parents[1]/"hajimu_stats.hjp"
with tempfile.TemporaryDirectory() as tmp:
    root=pathlib.Path(tmp);f=root/"test.jp"
    f.write_text(f'''取り込む "{plugin}" として S
var r=S["計測要約"]([1,null,2,3],"mm",0.95,0.1)
print(r[0])
for i in range(1,4):
    print(r[i])
end
for x in r[4]:
    print(x)
end
for x in r[5]:
    print(x)
end
for x in r[6]:
    print(x)
end
var empty=S["measurement_summary"]([null,null],"s",0.95,null)
print(empty[2])
print(empty[3])
print(empty[4])
print(empty[5])
print(empty[6])
var single=S["measurement_summary"]([5],"mm",0.95,null)
print(single[4][1])
print(single[4][7])
print(single[5])
print(S["measurement_summary"]([1,"2"],"mm",0.95,null))
print(S["measurement_summary"]([1,2],"mm",0.95,0))
''',encoding="utf8")
    r=subprocess.run([runtime,f],cwd=root,text=True,capture_output=True,timeout=30)
    assert r.returncode==0 and not r.stderr,r
    out=r.stdout.splitlines()
    assert out[:4]==["mm","4","3","1"],out
    valid=[1,2,3];se=statistics.stdev(valid)/math.sqrt(len(valid))
    expect=[2,1,1,1.5,2,2.5,3,se,.95,2-4.302652729911275*se,2+4.302652729911275*se,.1,.05]
    assert all(math.isclose(float(g),e,rel_tol=1e-5,abs_tol=1e-5) for g,e in zip(out[4:17],expect)),out
    assert out[17:]==["0","2","null","null","null","null","null","null","null","null"],out
print("PASS missing-aware unit summary, independent numerical oracle, t interval, single/all-missing, resolution distinction")
