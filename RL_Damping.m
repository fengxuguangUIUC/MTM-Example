function [DampingRatio,a] = RL_Damping(T1,T2,Z1,Z2,Tn)
    w1 = 2*pi/T1;
    w2 = 2*pi/T2;
    wn = 2*pi./Tn;
    a = 2*w1*w2/(w2^2-w1^2)*[w2 -w1;-1/w2 1/w1]*[Z1;Z2];
    DampingRatio = a(1)/2./wn + a(2)/2*wn;
end