%monopolo antenna collegata al suolo

clc; clear; close all;

f=300e6;
c=3e8;
lambda=c/f;

l=lambda/4; %lunghezza monopolo

m=monopole(GroundPlaneLength=4*lambda,GroundPlaneWidth=4*lambda,Height=l);  %comanado per creare un monopolo
% meshconfig(m, 'manual');
% figure; mesh(m, MaxEdgeLength=lambda/50);

figure; show (m);
figure; pattern(m, f, Type="efield");

%il campo è esattamente metà di quello normale, il piano di massa
%nonostante debba bloccare la radiazione comunque lascia passare un po' di
%campo poichè non è infinito

figure; current(m, f);

figure;
freq=linspace(50e6, 550e6, 11);
Z=impedance(m,freq);
plot(freq/1e6, real(Z), freq/1e6, imag(Z));

%l'antena è metà quindi più o meno i valori divenano la metà, la Z non è
%esattamente 75/2 ma in realtà anche nel dipolo non era 75 precisa


