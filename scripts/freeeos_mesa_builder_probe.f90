program reference
  implicit none
  integer :: id, mode, ios, count
  real(8) :: rhod, temp, eps(20), mat, tl, fl
  real(8) :: t,rho,rl,p,pl,cf,cp,qf,qp,sf,st,grada,rtp
  real(8) :: rmue,fh2,fhe2,fhe3,xmu1,xmu3,eta,gamma1,gamma2,gamma3
  real(8) :: h2rat,h2plusrat,lambda,gamma_e
  real(8) :: deg(3),pressure(3),density(3),energy(3),enthalpy(3),entropy(3)
  do
    read(*,*,iostat=ios) id,mode,rhod,temp,eps
    if (ios /= 0) exit
    mat=log(rhod)
    tl=log(temp)
    call free_eos(3,mode,-2,2,eps,20,mat,tl,fl,t,rho,rl,p,pl,cf,cp,qf,qp,sf,st,grada,rtp, &
      rmue,fh2,fhe2,fhe3,xmu1,xmu3,eta,gamma1,gamma2,gamma3,h2rat,h2plusrat,lambda,gamma_e, &
      deg,pressure,density,energy,enthalpy,entropy,count)
    write(*,'(a,1x,i6,1x,i8,1x,20(es25.16,1x))') 'RESULT',id,count,pressure,density,energy,entropy,gamma1,gamma2,gamma3,grada,xmu1,xmu3,eta,cp
  enddo
end program
