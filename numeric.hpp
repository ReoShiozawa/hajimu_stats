#pragma once
static double nativeNumber(const void* data,NumericDType type,int64_t i){
    check(data && i>=0,"不正な数値領域です");
    double x;
    switch(type){
        case NUMERIC_DTYPE_F64:x=static_cast<const double*>(data)[i];break;
        case NUMERIC_DTYPE_F32:x=static_cast<const float*>(data)[i];break;
        case NUMERIC_DTYPE_I64:{
            auto value=static_cast<const int64_t*>(data)[i];
            check(value>=-9007199254740991LL && value<=9007199254740991LL,"整数の精度範囲を超えています");
            x=double(value);break;
        }
        case NUMERIC_DTYPE_I32:x=static_cast<const int32_t*>(data)[i];break;
        case NUMERIC_DTYPE_BOOL:x=static_cast<const unsigned char*>(data)[i]!=0;break;
        default:throw runtime_error("未対応の数値型です");
    }
    check(isfinite(x),"有限数が必要です");
    return x;
}
static int vectorLength(const Value& v){
    return v.type==VALUE_NUMERIC_ARRAY?v.numeric_array.length:len(v);
}
static double element(const Value& v,int i){
    if(v.type==VALUE_NUMERIC_ARRAY){
        check(i>=0 && i<vectorLength(v),"ベクトルの範囲外です");
        return nativeNumber(v.numeric_array.data,v.numeric_array.dtype,i);
    }
    return num(at(v,i));
}
static double matrixElement(const Value& v,int i,int j){
    const auto& m=v.matrix;
    check(i>=0 && i<m.rows && j>=0 && j<m.cols,"行列の範囲外です");
    return nativeNumber(m.data,m.dtype,m.offset+int64_t(i)*m.row_stride+int64_t(j)*m.col_stride);
}
