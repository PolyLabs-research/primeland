#pragma once
// Generated from the archived calibration run. Units are seconds per trillion starts.
inline int choose(int p,int q,const Rates& rates){
    constexpr double cost[12][2]={
    {0.90762682, 21.31621838},
    {0.59461202, 10.10287526},
    {0.49453240, 3.73270137},
    {0.50826550, 2.24350171},
    {0.73910386, 12.72776142},
    {0.42405422, 9.36909532},
    {0.31283730, 4.78665799},
    {0.25266778, 2.79257332},
    {0.68036151, 12.17908168},
    {0.43179833, 11.56010147},
    {0.34933848, 7.88465092},
    {0.29611766, 3.66508442},
    };
    I h=I(p)*q;
    int base=h<31622776602LL?0:(h<316227766017LL?4:8);
    int best=0;
    double minimum=1e99;
    for(int i=0;i<4;i++){
        double score=cost[base+i][0]+cost[base+i][1]*rates[i];
        if(score<minimum){ minimum=score; best=i; }
    }
    return best;
}
