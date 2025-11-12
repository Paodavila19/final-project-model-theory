%%
clc;clear all; close all
%% Señales iniciales
load("Experimento_B.mat")
%%
figure('Name','Graficas de entrada')
subplot(321); plot(t1,u1, Color='#77AC30');title("Entrada 1 sujeto 1");
xlabel("Tiempo (s)");
ylabel("flujo de aire");
legend("U1");
grid on 
subplot(322); plot(t1,y1, Color='#77AC30');title("Salida 1 sujeto 1");
xlabel("Tiempo (s)");
ylabel("volumen");
legend("Y1");
grid on 

subplot(323); plot(tv,uv);title("Entrada 2 sujeto 1");
xlabel("Tiempo (s)");
ylabel("flujo de aire");
legend("Uv");
grid on 
subplot(324); plot(tv,yv);title("Salida 2 sujeto 1");
xlabel("Tiempo (s)");
ylabel("volumen");
legend("Yv");
grid on 

subplot(325); plot(t2,u2,Color='r');title("Entrada 1 sujeto 2");
xlabel("Tiempo (s)");
ylabel("flujo de aire");
legend("U2");
grid on 
%Salida
subplot(326); plot(t2,y2, Color='r');title("Salida 1 sujeto 2");
xlabel("Tiempo (s)");
ylabel("volumen");
legend("Y2");
grid on 
%% Eliminacion de offset
U1_=detrend(u1);
Y1_=detrend(y1);
Uv_=detrend(uv);
Yv_=detrend(yv);
U2_=detrend(u2);
Y2_=detrend(y2);
%% Periodo
pos_period=find(t1>=1.64 & t1<=9.01);
t1p=t1(pos_period);
U1_p=U1_(pos_period);
Y1_p= Y1_(pos_period);
pos_period=find(tv>=1.13 & tv<=9.77);
tvp=tv(pos_period);
Uv_p=Uv_(pos_period);
Yv_p= Yv_(pos_period);
pos_period=find(t2>=5.2 & t2<=12.5);
t2p=t2(pos_period);
U2_p=U2_(pos_period);
Y2_p= Y2_(pos_period);
%% Analisis de Fs
ts= min(diff(t1));
fs=1/ts;
fsn=128;
fsn1=2000;
fsn2=10000;
n=round(fs/fsn);
t1f=downsample(t1p,n);
tvf=downsample(tvp,n);
t2f=downsample(t2p,n);
U1p=downsample(U1_p,n);
Uvf=downsample(Uv_p,n);
U2p=downsample(U2_p,n);
Y1f=downsample(Y1_p,n);
Yvf=downsample(Yv_p,n);
Y2f=downsample(Y2_p,n);

%%
Y=fft(U1p);
L=length(U1p);
P2=abs(Y/L);
P1_1=P2(1:L/2+1);
P1_1(2:end-1)=2*P1_1(2:end-1);
T=diff(t1f);
f1=1/T(1)*(0:(L/2))/L;

Y=fft(U2p);
L=length(U2p);
P2=abs(Y/L);
P1_2=P2(1:L/2+1);
P1_2(2:end-1)=2*P1_2(2:end-1);
T=diff(t2f);
f2=1/T(1)*(0:(L/2))/L;

Fs=(1/T(1)/2); 
[num1,den1]=butter(2,[27 29]./Fs, 'stop'); 
U1f=filtfilt(num1,den1,U1p); 
U2f=filtfilt(num1,den1,U2p); 
[num2,den2]=butter(2,[49 51]./Fs, 'stop'); 
U1f=filtfilt(num2,den2,U1f); 
U2f=filtfilt(num2,den2,U2f); 

Y=fft(U1f);
L=length(U1f);
P2=abs(Y/L);
P1_1f=P2(1:L/2+1);
P1_1f(2:end-1)=2*P1_1f(2:end-1);
T=diff(t1f);
f1f=1/T(1)*(0:(L/2))/L;

Y=fft(U1f);
L=length(U1f);
P2=abs(Y/L);
P1_2f=P2(1:L/2+1);
P1_2f(2:end-1)=2*P1_2f(2:end-1);
T=diff(t1f);
f2f=1/T(1)*(0:(L/2))/L;

figure('name','FFT U1 y U2')
subplot(221);
plot(f1,P1_1);title('FFT in 1 Sujeto 1 sin filtrar', LineWidth=3)
subplot(222)
plot(f2,P1_2);title('FFT in 1 Sujeto 1 filtrada', LineWidth=3)
subplot(223);
plot(f1f,P1_1f);title('FFT in 1 Sujeto 2 sin filtrar',LineWidth=3)
subplot(224)
plot(f2f,P1_2f);title('FFT in 1 Sujeto 2 filtrada',LineWidth=3)

%%
figure('Name','Señales procesadas')
subplot(321); plot(t1f,U1f, Color='#77AC30');title("Entrada 1 suejeto 1 procesada");
xlabel("Tiempo(s)");
ylabel("flujo de aire");
legend("U1");
grid on 
%Salida
subplot(322); plot(t1f,Y1f, Color='#77AC30');title("Salida 1 suejeto 1 procesada");
xlabel("Tiempo(s)");
ylabel("volumen");
legend("Y1");
grid on 
%Entrada
subplot(323); plot(tvf,Uvf);title("Entrada 2 sujeto 1 procesada");
xlabel("Tiempo(s)");
ylabel("flujo de aire");
legend("U2");
grid on 
%Salida
subplot(324); plot(tvf,Yvf);title("Salida 2 sujeto 1 procesada");
xlabel("Tiempo(s)");
ylabel("volumen");
legend("Y2");
grid on 
subplot(325); plot(t2f,U2f,Color='r');title("Estrada 1 sujeto 2 procesada");
xlabel("Tiempo(s)");
ylabel("flujo de aire");
legend("U2");
grid on 
%Salida
subplot(326); plot(t2f,Y2f,Color='r');title("Salida 1 sujeto 2 procesada");
xlabel("Tiempo(s)");
ylabel("volumen");
legend("Y2");
grid on 

%% Pruebas parametricas
% se crean los iddata
ts1=min(diff(t1f));
tsv=min(diff(tvf));
data_1=iddata(Y1f,U1f,ts1);
data_2=iddata(Yvf,Uvf,tsv);
nk1=delayest(data_1);
nk2=delayest(data_2);
%% Modelo ARX
NN=struc(1:3,1:3,1:3);
v=arxstruc(data_1,data_2,NN);
[orden_f_arx,v_mod]=selstruc(v,"AIC");
M_arx=arx(data_1,'na',orden_f_arx(1,1),'nb',orden_f_arx(1,2),'nk',orden_f_arx(1,3));
present(M_arx)
[yse_v_arx,fit_e_v_arx,x0e_v_arx]=compare(data_2,M_arx);
[error_arx_v]=errorx(data_2.y,yse_v_arx.y);
[yse_e_arx,fit_e_e_arx,x0e_e_arx]=compare(data_1,M_arx);
[error_arx_e]=errorx(data_1.y,yse_e_arx.y);
%% Modelo ARMAX 
na=1:1:3;
nb=1:1:3;
nc=1:1:3;
nk=1:1:3;
NN = struc(na,nb,nc,nk); 
models = cell(size(NN,1),1);
for ct = 1:size(NN,1)
   models{ct} = armax(data_1, NN(ct,:));
end
Varmax = aic(models{:},'AICc');
[Vmin1,I1] = min(Varmax);
M_armax=models{I1};
orden_f_armax=[M_armax.na,M_armax.nb,M_armax.nc,M_armax.nk];
present(M_armax);
[yse_v_armax,fit_e_v_armax,x0e_v_armax]=compare(data_2,M_armax);
[V]=errorx(data_2.y,yse_v_armax.y);
[yse_e_armax,fit_e_e_armax,x0e_e_armax]=compare(data_1,M_armax);
%% Modelo BJ
datos3(1,1)="Nb";
datos3(2,1)="Nc";
datos3(3,1)="Nd";
datos3(4,1)="Nf";
datos3(5,1)="Nk";
datos3(6,1)="Fit";
datos3(7,1)="MSE";
i=2;
matrix_bj2=[];
matrix_bj=[];
for nb=1:1:3
    for nc=1:1:3
        for nd=1:1:3
            for nf=1:1:3
                for nk=1:1:3
                    BJ=bj(data_1,'nb',nb,'nc',nc,'nd',nd,'nf',nf,'nk',nk);
                    datos3(1,i)=nb;
                    datos3(2,i)=nc;
                    datos3(3,i)=nd;
                    datos3(4,i)=nf;
                    datos3(5,i)=nk;
                    
                    datos3(6,i)=BJ.Report.Fit.FitPercent;
                    datos3(7,i)=BJ.Report.Fit.MSE;
                    [yp_3,fit_3,datos_i_3]=compare(data_2,BJ);
                    [V3]=errorx(data_2.y,yp_3.y);
                    matrix_bj2=[matrix_bj2;[V3,nb,nc,nd,nf,nk]];
                    datos3=[nb,nc,nd,nf,nk];
                    d3=sum(datos3);
                    N=length(U1f);
                    [Vmin1]=aic_(V3,d3,N);
                    matrix_bj=[matrix_bj;[Vmin1,nb,nc,nd,nf,nk]];
                    matrix_2bj=matrix_bj';
                    matrix_bj_1= matrix_2bj(1,:);
                    i=i+1;
                end
            end
        end
    end
end
                
valor_minimo2=min(matrix_bj_1);
pos_bj_1=find(matrix_bj_1==valor_minimo2);
orden_bj=matrix_2bj(:,pos_bj_1);
orden_f_bj=[orden_bj(2,1),orden_bj(3,1),orden_bj(4,1),orden_bj(5,1),orden_bj(6,1)];
M_BJ=bj(data_1,'nb',orden_f_bj(1,1),'nc',orden_f_bj(1,2),'nd',orden_f_bj(1,3),'nf',orden_f_bj(1,4),'nk',orden_f_bj(1,5));
present(M_BJ);
[yse_v_bj,fit_e_v_bj,x0e_v_bj]=compare(data_2,M_BJ);
[yse_e_bj,fit_e_e_bj,x0e_e_bj]=compare(data_1,M_BJ);
%% Modelo OE
datos4(1,1)="Nb";
datos4(2,1)="Nf";
datos4(3,1)="Nk";
datos4(4,1)="Fit";
datos4(5,1)="MSE";
i=2;
matrix_oe2=[];
matrix_oe=[];
for nb=1:1:3
    for nf=1:1:3
        for nk=1:1:3            
                OE=oe(data_1,'nb',nb,'nf',nf,'nk',nk);
                datos4(1,i)=nb;
                datos4(2,i)=nf;
                datos4(3,i)=nk;
                datos4(4,i)=OE.Report.Fit.FitPercent;
                datos4(5,i)=OE.Report.Fit.MSE;
                [yp_2,fit_2,datos_i_2]=compare(data_2,OE);
                [V2]=errorx(data_2.y,yp_2.y);
                matrix_oe2=[matrix_oe2;[V2,nb,nf,nk]];
                datos2=[nb,nf,nk];
                d2=sum(datos2);
                N=length(U1f);
                [Vmin]=aic_(V2,d2,N);
                matrix_oe=[matrix_oe;[Vmin,nb,nf,nk]];
                matrix_2=matrix_oe';
                matrix_oe_1= matrix_2(1,:);
                i=i+1;
        end
    end
end
valor_minimo1=min(matrix_oe_1);
pos_oe_1=find(matrix_oe_1==valor_minimo1);
orden_oe=matrix_2(:,pos_oe_1);
orden_f_oe=[orden_oe(2,1),orden_oe(3,1),orden_oe(4,1)];
M_OE=oe(data_1,'nb',orden_f_oe(1,1),'nf',orden_f_oe(1,2),'nk',orden_f_oe(1,3));
[yse_v_oe,fit_e_v_oe,x0e_v_oe]=compare(data_2,M_OE);
[yse_e_oe,fit_e_e_oe,x0e_e_oe]=compare(data_1,M_OE);

%%
figure('Name','comparacion de modelos Evaluacion')
subplot(221);
compare(data_1,M_arx);
subplot(222);
compare(data_1,M_armax);
subplot(223);
compare(data_1,M_BJ);
subplot(224);
compare(data_1,M_OE);

figure('Name','comparacion de modelos Validacion')
subplot(221);
compare(data_2,M_arx);
subplot(222);
compare(data_2,M_armax);
subplot(223);
compare(data_2,M_BJ);
subplot(224);
compare(data_2,M_OE);
%% De discreto a continuo
%
M_arxc = d2c(M_arx,'tustin');
M_ARMAXc = d2c(M_armax,'tustin');
M_OEc = d2c(M_OE,'tustin');
M_BJc = d2c(M_BJ,'tustin');
%% Mostrar continuo
present(M_arxc);
present(M_ARMAXc);
present(M_OEc);
present(M_BJc);          
%% Tabla comparativa
modelos=["ARX";"ARMAX";"BJ";"OE"];
fit_e=[fit_e_e_arx;fit_e_e_armax;fit_e_e_bj;fit_e_e_oe];
fit_v=[fit_e_v_arx;fit_e_v_armax;fit_e_v_bj;fit_e_v_oe];
error=[error_arx_v,V,V3,V2];
orden_f_oe_s=string([orden_f_oe]);
orden_f_oe_s=join(orden_f_oe_s);
orden_f_arx_s=string([orden_f_arx]);
orden_f_arx_s=join(orden_f_arx_s);
orden_f_armax_s=string([orden_f_armax]);
orden_f_armax_s=join(orden_f_armax_s);
orden_f_bj_s=string([orden_f_bj]);
orden_f_bj_s=join(orden_f_bj_s);
orden=[orden_f_arx_s;orden_f_armax_s;orden_f_bj_s;orden_f_oe_s];
T=table(modelos,fit_e,fit_v,error',orden);
present(T)
writetable(T,"Tabla_comparativa_modelos.xlsx","Sheet","Hoja_1")
%% Encontrar mejor modelo
i=0;
vector_vmin_tabla=[];
for a=1:1:4
    orden_p_aic=str2num(orden(i+1,1));
    d4=sum(orden_p_aic);
    [vmin_tabla]=aic_(error(i+1),d4,N);
    vector_vmin_tabla=[vector_vmin_tabla;vmin_tabla];
    i=i+1;
end
vector_vmin_tabla_f=min(vector_vmin_tabla);
pos_f=find(vector_vmin_tabla==vector_vmin_tabla_f);
modelo_f=T(pos_f,:);
present(modelo_f)



%%
ypred_OE = lsim(M_OEc,U1f,t1f);
figure('Name','real vs predicho OE Evaluacion')
plot(t1f,Y1f,'m','LineStyle','--','LineWidth',2)
hold on
plot(t1f,ypred_OE,'b','LineStyle',':','LineWidth',2); 
legend('Y','Y predicha por OE')
title('Actual vs Predicho OE evaluación')
xlabel('Tiempo (s)')
ylabel('Amplitud')


ypred_OEv = lsim(M_OEc,Uvf,tvf);
figure('Name','real vs predicho OE Validacion')
plot(tvf,ypred_OEv,'m','LineStyle','--','LineWidth',1.5); 
hold on
plot(tvf,Yvf,'b','LineStyle',':','LineWidth',0.5)
legend('Y predicha por OE','Y')
title('Actual vs Predicho OE validación')
xlabel('Tiempo (s)')
ylabel('Amplitud')


%%

global t1f U1f
Hs=tf(M_OEc);
Np=8; 
pararef=[M_OEc.B(1) M_OEc.B(2) M_OEc.B(3) M_OEc.B(4) M_OEc.F(1) M_OEc.F(2) M_OEc.F(3) M_OEc.F(4) ]; % se establecen los valores dados
para=zeros(size(pararef));
step=5; 
num_steps=2*(50/step)+1;
J=zeros(num_steps,Np);
para_change=[-50:step:50];
for i=1:Np
    for k=1:num_steps;
        para=pararef;
        para(i)=pararef(i)*(1+para_change(k)/100);       
            ypred = fn_sys(para);
            e=ypred-Y1f;
            J(k,i)=sum(e.^2);
    end
end
figure('name','Sensibiliadad de los parametros')
for i=1:Np
    plot(para_change,J(:,i),LineWidth=2)
    hold on
end
legend('A','B','C','D','E','F','G','H')
title('Gráfica de sensibilidad de parámetros')
xlabel('Variación en los parámetros');
ylabel('Variación en J');

%%

global t2f U2f Y2f pararef
C=M_OEc.B(3);
F=M_OEc.F(2);

theta_init=[C F];
[theta,Fval,exitflag,output]=fminsearch('fn_coste',theta_init);
%exitflag-> 1 converge
disp('');
disp('valores de tetha obtenidos: ');
disp(theta);
disp(output);

num=[pararef(1) pararef(2) theta(1) pararef(4)];
den=[pararef(5) theta(2) pararef(7) pararef(8)];
Hs=tf(num,den);
ypred=lsim(Hs,U2f,t2f);
figure('name','comparacion de la salida');
plot(t2f,Y2f,'-',t2f,ypred,'--',LineWidth=2);
legend('Real','Predicha');
