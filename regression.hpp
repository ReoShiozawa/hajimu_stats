#pragma once

// 切片を含む単回帰。大きなオフセットがあっても予測と残差は中心化した座標で計算する。
struct LinearFit {
    Vec x,y;
    Moments u,v;
    double slope,sd,r2;
    explicit LinearFit(Args a): x(sample(a[0],3)),y(sample(a[1],3)),u(x),v(y) {
        check(x.size()==y.size() && x.size()<=200000,"同じ長さの3〜20万組が必要です");
        check(u.ss>0,"説明変数が定数です");
        Sum xy;
        for(size_t i=0;i<x.size();++i) xy.add(u.center(x[i])*v.center(y[i]));
        slope=finiteResult(xy.get()/u.ss);
        Sum residuals;
        for(size_t i=0;i<x.size();++i) {
            double e=residual(i);
            residuals.add(e*e);
        }
        double sse=residuals.get();
        sd=sqrt(sse/(u.n-2));
        r2=v.ss?clamp(1-sse/v.ss,0.,1.):1.;
    }
    double residual(size_t i)const{return v.center(y[i])-slope*u.center(x[i]);}
    double predict(double z)const{return finiteResult(v.mean()+slope*u.center(z));}
    double leverage(double z)const{
        double d=u.center(z)/sqrt(u.ss);
        return finiteResult(1/u.n+d*d);
    }
};

Value regression(int,Args a) {
    LinearFit fit(a);
    return arrayResult({fit.predict(0),fit.slope,fit.r2,fit.sd,fit.u.n-2,fit.sd/sqrt(fit.u.ss)});
}
Value regressionCI(int,Args a) {
    LinearFit fit(a);
    double x0=num(a[2]),h=fit.leverage(x0),p=fit.predict(x0);
    double scale=fit.sd*bm::quantile(bm::complement(bm::students_t(fit.u.n-2),tail(a[3])));
    double ci=scale*sqrt(h),pi=scale*sqrt(1+h);
    return arrayResult({p,p-ci,p+ci,p-pi,p+pi});
}
Value regressionDiagnostics(int,Args a) {
    LinearFit fit(a);
    vector<Vec> rows;
    for(size_t i=0;i<fit.x.size();++i){
        double x=fit.x[i],e=fit.residual(i),h=min(1.,fit.leverage(x));
        Vec row{fit.predict(x),finiteResult(e),h};
        // 完全な当てはまりや、取り除くとランクが落ちる点の影響度は定義しない。
        if(fit.sd>0 && 1-h>32*numeric_limits<double>::epsilon()){
            double z=finiteResult(e/fit.sd/sqrt(1-h));
            row.push_back(z);
            row.push_back(finiteResult(z*z*h/(2*(1-h))));
        }
        rows.push_back(std::move(row));
    }
    auto result=hajimu_array();
    for(auto& values:rows){
        auto row=arrayResult(values);
        while(row.array.length<5) hajimu_array_push(&row,hajimu_null());
        hajimu_array_push(&result,row);
    }
    return result;
}

// 全群の平均順位の標本分散を使うと、同順位の補正を両検定で共有できる。
template<bool two> Value rankTest(int,Args a){
    vector<Vec> rows;
    if constexpr(two) rows={sample(a[0]),sample(a[1])};
    else rows=groups(a[0]);
    Vec pooled;
    for(auto& row:rows){
        check(row.size()<=1000000-pooled.size(),"合計100万標本までです");
        pooled.insert(pooled.end(),row.begin(),row.end());
    }
    Vec rank=ranks(pooled);
    Moments all(rank);
    double s2=all.var();
    check(s2>0,"すべて同順位です");
    if constexpr(two){
        double n=rows[0].size(),m=rows[1].size();
        double u=accumulate(rank.begin(),rank.begin()+rows[0].size(),0.)-n*(n+1)/2;
        double z=(u-n*m/2)/sqrt(n*m/all.n*s2);
        return arrayResult({u,z,2*bm::cdf(bm::complement(bm::normal(),abs(z))),u/(n*m)});
    }else{
        size_t i=0;
        Sum between;
        for(auto& row:rows){
            double sum=0;
            for(size_t j=0;j<row.size();++j) sum+=all.center(rank[i++]);
            between.add(sum*sum/row.size());
        }
        return chiResult(between.get()/s2,rows.size()-1);
    }
}
