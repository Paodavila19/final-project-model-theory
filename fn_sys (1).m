function ypred = fn_sys(params)
    global t1f U1f %parametros globales, asi podrán aplicarse los mismos
    A=params(1);
    B=params(2);
    C=params(3);
    D=params(4);
    E=params(5);
    F=params(6);
    G=params(7);
    H=params(8);
    num=[(A) (B) (C) (D) ]; % numerador necesario función de transferencia
    den=[(E) (F) (G) (H)]; %necesario para la función de transferencia (denominador)
    Hs=tf(num,den); 
    ypred=lsim(Hs,U1f,t1f);

end