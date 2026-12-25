function PHD_CI(m,n,l,alpha)
x= norminv((alpha/2),0,1);
phdCIl=0.5-(-1*x*sqrt(1/(32*m*n*l)))
phdCIR=0.5+(-1*x*sqrt(1/(32*m*n*l)))
end