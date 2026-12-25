function pHD= PHD(plain, cipher)
[m,n,c]=size(plain);
s=n*m*c;
im1 = de2bi(plain,8);
im2 = de2bi(cipher,8);
HD=bitxor(im1,im2);
pHD=sum(sum(HD))/(s*8);
end