program stel_mesa_reference_smoke
  use const_def, only: dp, crad
  use const_lib, only: const_init
  use chem_def, only: num_chem_isos
  use chem_lib, only: chem_init, chem_get_iso_id, basic_composition_info
  use math_lib, only: math_init
  use eos_def, only: num_eos_basic_results, num_eos_d_dxa_results, &
    i_lnPgas, i_lnE, i_lnS, i_Cv, i_chiRho, i_chiT, i_gamma1, i_grad_ad, &
    i_lnfree_e, i_eta, i_frac, num_eos_frac_results
  use eos_lib, only: eos_init, alloc_eos_handle, eosDT_get, eosPT_get, free_eos_handle
  use kap_def, only: num_kap_fracs, Kap_General_Info
  use kap_lib, only: kap_init, alloc_kap_handle, kap_ptr, kap_get, &
    kap_get_radiative_opacity, free_kap_handle
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  integer, parameter :: ns=16
  character(len=8), parameter :: names(ns)=[character(len=8) :: &
    'h1','h2','he3','he4','li7','be7','b8','c12','n13','c13','n14','o15','n15','o16','f17','o17']
  integer, pointer :: chem_id(:), net_iso(:)
  integer :: i, j, eh, kh, ierr, ios, id
  real(dp) :: rho,t,xa(ns),xh,xhe,z,abar,zbar,z2bar,z53bar,ye,corr,sumx
  real(dp) :: res(num_eos_basic_results), dr(num_eos_basic_results), dt(num_eos_basic_results)
  real(dp) :: rp(num_eos_basic_results), pr(num_eos_basic_results), pt(num_eos_basic_results)
  real(dp) :: dx(num_eos_d_dxa_results,ns), dxpt(num_eos_d_dxa_results,ns)
  real(dp) :: pg, totalp, rho_pt, logrho_pt, dlnrho_dlnp, dlnrho_dlnT
  real(dp) :: kap_total, kdr, kdt, kdx(ns), kfracs(num_kap_fracs)
  real(dp) :: kap_rad, krdr, krdt, lowT, highT, type2, xc, xn, xo, xne
  type(Kap_General_Info), pointer :: rq

  call const_init('',ierr)
  if (ierr /= 0) stop 1
  call math_init()
  call chem_init('isotopes.data',ierr)
  if (ierr /= 0) stop 2
  allocate(chem_id(ns),net_iso(num_chem_isos))
  net_iso=0
  do i=1,ns
    j=chem_get_iso_id(trim(names(i)))
    if (j<1 .or. j>num_chem_isos) stop 3
    if (net_iso(j)/=0) stop 4
    chem_id(i)=j
    net_iso(j)=i
  enddo
  call eos_init('',.true.,ierr)
  if (ierr/=0) stop 5
  eh=alloc_eos_handle(ierr)
  if (ierr/=0) stop 6
  call kap_init(.true.,'',ierr)
  if (ierr/=0) stop 7
  kh=alloc_kap_handle(ierr)
  if (ierr/=0) stop 8
  call kap_ptr(kh,rq,ierr)
  if (ierr/=0) stop 9
  rq%use_Type2_opacities=.false.
  do
    read(*,*,iostat=ios) id,rho,t,xa
    if (ios<0) exit
    if (ios/=0) stop 10
    if (rho<=0 .or. t<=0 .or. minval(xa)<0 .or. abs(sum(xa)-1)>1d-10) stop 11
    call basic_composition_info(ns,chem_id,xa,xh,xhe,z,abar,zbar,z2bar,z53bar,ye,corr,sumx)
    call eosDT_get(eh,ns,chem_id,net_iso,xa,rho,log10(rho),t,log10(t),res,dr,dt,dx,ierr)
    if (ierr/=0) then
      write(*,*) 'EOS_FAIL ',id,ierr
      stop 12
    endif
    pg=exp(res(i_lnPgas))
    totalp=pg+crad*t**4/3d0
    if (.not.all(ieee_is_finite([pg,totalp,res(i_lnE),res(i_lnS),res(i_Cv),res(i_gamma1)]))) stop 13
    if (pg<=0 .or. res(i_Cv)<=0 .or. res(i_gamma1)<=0) stop 14
    call eosPT_get(eh,ns,chem_id,net_iso,xa,pg,log10(pg),t,log10(t), &
      rho_pt,logrho_pt,dlnrho_dlnp,dlnrho_dlnT,rp,pr,pt,dxpt,ierr)
    if (ierr/=0) then
      write(*,*) 'EOS_PT_FAIL ',id,ierr
      stop 15
    endif
    if (.not.ieee_is_finite(rho_pt) .or. rho_pt<=0) stop 16
    call kap_get(kh,ns,chem_id,net_iso,xa,log10(rho),log10(t), &
      res(i_lnfree_e),dr(i_lnfree_e),dt(i_lnfree_e),res(i_eta),dr(i_eta),dt(i_eta), &
      kfracs,kap_total,kdr,kdt,kdx,ierr)
    if (ierr/=0) then
      write(*,*) 'KAP_FAIL ',id,ierr
      stop 17
    endif
    xc=xa(8)+xa(10); xn=xa(9)+xa(11)+xa(13); xo=xa(12)+xa(14)+xa(16); xne=0d0
    call kap_get_radiative_opacity(kh,xh,z,xc,xn,xo,xne,log10(rho),log10(t), &
      lowT,highT,type2,kap_rad,krdr,krdt,ierr)
    if (ierr/=0) then
      write(*,*) 'KAP_RAD_FAIL ',id,ierr
      stop 18
    endif
    if (.not.all(ieee_is_finite([kap_total,kap_rad])) .or. min(kap_total,kap_rad)<=0) stop 19
    write(*,'(a,1x,i0,1x,*(es25.16,1x))') 'RESULT',id,rho,t,xh,z,corr,pg,totalp, &
      exp(res(i_lnE)),exp(res(i_lnS)),res(i_Cv),res(i_chiRho),res(i_chiT),res(i_gamma1),res(i_grad_ad), &
      kap_total,kap_rad,lowT,highT,type2,rho_pt,res(i_frac:i_frac+num_eos_frac_results-1)
    write(*,'(a,1x,i0,1x,*(es25.16,1x))') 'EOS_DXA',id,dx
  enddo
  call free_kap_handle(kh)
  call free_eos_handle(eh)
end program stel_mesa_reference_smoke
