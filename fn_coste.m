function J=fn_coste(theta)
    global t2f U2f Y2f pararef

    num=[pararef(1) pararef(2) theta(1) pararef(4)];
    den=[pararef(5) theta(2) pararef(7) pararef(8)];
    Hs=tf(num,den);
    
    ypred=lsim(Hs,U2f,t2f);
    e=Y2f-ypred;
    J=sum(e.^2);
end