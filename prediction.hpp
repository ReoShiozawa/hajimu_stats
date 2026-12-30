#pragma once

// ラベルの列順は呼び出し側で明示。数値の大小で列を並べ替えない。
struct LabelOrder {
    Vec labels;
    map<double,int> ids;
    explicit LabelOrder(const Value& v){
        int n=vectorLength(v);
        check(n>=2 && n<=512,"クラス数は2〜512です");
        labels=sample(v);
        for(int j=0;j<n;++j)
            check(ids.emplace(labels[j],j).second,"クラス一覧に重複があります");
    }
    int index(double x) const {
        auto found=ids.find(x);
        check(found!=ids.end(),"クラス一覧にないラベルです");
        return found->second;
    }
};

struct Evaluation {
    int n;
    Vec weights;
    double total;
    Evaluation(Args a,const Value* w):n(vectorLength(a[0])){
        check(n>0 && n<=1000000 && vectorLength(a[1])==n,"正解と予測は同じ長さの1〜100万件です");
        if(w){
            check(vectorLength(*w)==n,"標本重みの件数が一致しません");
            weights=sample(*w);
            Sum sum;
            for(double x:weights){
                check(x>=0,"標本重みは非負です");
                sum.add(x);
            }
            total=sum.get();
            check(total>0,"正の標本重みが必要です");
        }else{
            weights.assign(n,1);
            total=n;
        }
    }
};

static Value classificationReport(int argc,Args a){
    LabelOrder classes(a[2]);
    Evaluation rows(a,argc==4?&a[3]:nullptr);
    int c=int(classes.labels.size());
    Vec truth(c),guesses(c);
    vector<Vec> matrix(c,Vec(c)),detail;
    for(int i=0;i<rows.n;++i){
        int t=classes.index(element(a[0],i)),p=classes.index(element(a[1],i));
        matrix[t][p]+=rows.weights[i];
        truth[t]+=rows.weights[i]; guesses[p]+=rows.weights[i];
    }
    double accuracy=0,macro=0,weighted=0,balanced=0;
    int represented=0;
    for(int i=0;i<c;++i){
        double hits=matrix[i][i],support=truth[i];
        double precision=guesses[i]?hits/guesses[i]:0;
        double recall=support?hits/support:0;
        double f1=precision+recall?2*precision*recall/(precision+recall):0;
        accuracy+=hits/rows.total; macro+=f1/c; weighted+=f1*(support/rows.total);
        if(support){balanced+=recall;++represented;}
        detail.push_back({classes.labels[i],precision,recall,f1,support});
    }
    Value out=arrayResult({accuracy,macro,weighted,balanced/represented});
    for(auto table:{&matrix,&detail}){
        auto result=hajimu_array();
        for(auto& row:*table) hajimu_array_push(&result,arrayResult(row));
        hajimu_array_push(&out,result);
    }
    return out;
}

static Value probabilityScores(int,Args a){
    LabelOrder classes(a[2]);
    int n=vectorLength(a[0]),c=int(classes.labels.size()),k=integer(a[3],1,c);
    const Value& p=a[1];
    bool matrix=p.type==VALUE_MATRIX;
    check(n>0 && n<=1000000 && n<=4000000/c && (matrix?p.matrix.rows:len(p))==n,
          "正解件数と確率の行数をそろえてください（100万行・400万セルまで）");
    double first=0,hits=0;
    Sum loss,brier;
    Vec row(c);
    for(int i=0;i<n;++i){
        int t=classes.index(element(a[0],i));
        check((matrix?p.matrix.cols:vectorLength(at(p,i)))==c,"確率の列数とクラス数が一致しません");
        Sum sum;
        for(int j=0;j<c;++j){
            row[j]=prob(matrix?matrixElement(p,i,j):element(at(p,i),j));
            sum.add(row[j]);
        }
        double total=sum.get();
        check(abs(total-1)<=1e-6,"確率の行和は1でなければなりません");
        int above=0;
        for(int j=0;j<c;++j){
            above+=row[j]>row[t] || (row[j]==row[t] && j<t);
            double diff=row[j]/total-double(j==t);
            brier.add(diff*diff);
        }
        first+=above==0;hits+=above<k;
        loss.add(-log(max(row[t]/total,1e-15)));
    }
    return arrayResult({first/n,hits/n,loss.get()/n,brier.get()/n});
}

static Value regressionScores(int argc,Args a){
    Evaluation rows(a,argc==3?&a[2]:nullptr);
    auto actual=sample(a[0]),pred=sample(a[1]);
    // 重み0の標本は基準点にも使わない。誤差の二乗を直接足す代わりにノルムを更新する。
    auto positive=find_if(rows.weights.begin(),rows.weights.end(),[](double w){return w>0;});
    double base=actual[positive-rows.weights.begin()],rmse=0,sd=0,largest=0;
    Sum mean,mae,bias;
    for(int i=0;i<rows.n;++i) if(rows.weights[i])
        mean.add((actual[i]-base)*(rows.weights[i]/rows.total));
    double offset=mean.get();
    for(int i=0;i<rows.n;++i) if(rows.weights[i]){
        double w=rows.weights[i]/rows.total,d=finiteResult(pred[i]-actual[i]);
        mae.add(w*abs(d));bias.add(w*d);
        largest=max(largest,abs(d));
        rmse=hypot(rmse,sqrt(w)*d);
        sd=hypot(sd,sqrt(w)*((actual[i]-base)-offset));
    }
    double ratio=sd?rmse/sd:0;
    return arrayResult({mae.get(),rmse,sd?1-ratio*ratio:double(!rmse),bias.get(),largest});
}

static Value intervalScores(int,Args a){
    int n=vectorLength(a[0]);
    check(n>0 && n<=1000000 && n==vectorLength(a[1]) && n==vectorLength(a[2]),
          "正解と上下限は同じ長さの1〜100万件です");
    double penalty=1/tail(a[3]),below=0,above=0;
    Sum width,score;
    for(int i=0;i<n;++i){
        double y=element(a[0],i),lo=element(a[1],i),hi=element(a[2],i);
        check(lo<=hi,"区間の上下限が逆です");
        below+=y<lo; above+=y>hi;
        width.add((hi-lo)/n);
        score.add((hi-lo+penalty*max({lo-y,y-hi,0.}))/n);
    }
    return arrayResult({(n-below-above)/n,width.get(),score.get(),below/n,above/n});
}
