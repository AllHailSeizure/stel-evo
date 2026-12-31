! Independent wrapper around authenticated current MESA Steffen coefficients.
! No upstream source code bundled. This is conditional current-source low-T
! preprocessing, not a claim about the unavailable old Ferguson implementation.
program outer_ferg_diagnostic
  use interp_1d_def, only: pm_work_size
  use interp_1d_pm_sg, only: mk_pmcub_sg
  implicit none
  integer :: nr,nt,nquery,i,j,k,l,lo,ix,iy,ios,id,err,n1
  real, allocatable :: rs(:),ts(:),vals(:,:),old(:,:)
  real, allocatable, target :: fc(:,:),wc(:),fs(:,:,:)
  real, pointer :: a(:),work(:)
  real, target :: c4(16),w4(4*pm_work_size)
  real, pointer :: p4(:),pw4(:)
  real :: lr,lt,rphys,t6,dx,dy,tt(4),f4(4,4),v
  real(8) :: rlog,tlog,rounded
  character(len=8) :: formatted
  read(*,*,iostat=ios) nr,nt,nquery
  if (ios /= 0 .or. nr < 4 .or. nt < 4 .or. nquery < 1) stop 2
  allocate(rs(nr),ts(nt),vals(nr,nt),old(nr,nt),fc(4*nr,nt),wc(nr*pm_work_size))
  read(*,*) rs
  read(*,*) ts
  do j=1,nt
    read(*,*) vals(:,j)
  end do
  ! Explicit current Ferguson default smoothing below logT=3.3;
  ! do not change source data elsewhere. Original source single precision.
  do l=1,10
    old=vals; n1=max(1,nr-l/2)
    do j=1,nt-1
      if (ts(j) > 3.3) exit
      if (j == 1) then
        vals(n1:nr,j)=(old(n1:nr,j)+old(n1:nr,j+1))/2
      else
        vals(n1:nr,j)=(old(n1:nr,j-1)+old(n1:nr,j)+old(n1:nr,j+1))/3
      end if
    end do
  end do
  fc=0;work=>wc
  do j=1,nt
    a=>fc(:,j)
    do i=1,nr
      a(4*i-3)=vals(i,j)
    end do
    call mk_pmcub_sg(rs,nr,a,.false.,pm_work_size,work,'outer R',err)
    if (err /= 0) stop 3
  end do
  p4=>c4;pw4=>w4
  do k=1,nquery
    read(*,*,iostat=ios) id,rlog,tlog
    if (ios /= 0) stop 4
    ! Match current eval_ferg single precision coordinate conversion, and
    ! its explicitly documented source boundary epsilon at exact grid edges.
    rphys=real(10d0**rlog); t6=real(10d0**(tlog-6d0))
    lr=log10(rphys); lt=log10(t6*1e6)
    if (rlog < dble(rs(1))-1d-12 .or. rlog > dble(rs(nr))+1d-12) stop 5
    if (tlog < dble(ts(1))-1d-6 .or. tlog > dble(ts(nt))+1d-6) stop 5
    lr=min(max(lr,rs(1)+1e-6),rs(nr)-1e-6)
    lt=min(max(lt,ts(1)+1e-6),ts(nt)-1e-6)
    ix=1
    do i=1,nr-1
      if (lr >= rs(i) .and. lr < rs(i+1)) ix=i
    end do
    iy=1
    do j=1,nt-1
      if (lt >= ts(j) .and. lt < ts(j+1)) iy=j
    end do
    dx=lr-rs(ix)
    if (iy==1) then
      lo=1
    else if (iy>=nt-1) then
      lo=iy-2
    else
      lo=iy-1
    end if
    p4=0
    do j=1,4
      i=lo+j-1;tt(j)=ts(i);a=>fc(:,i)
      p4(4*j-3)=a(4*ix-3)+dx*(a(4*ix-2)+dx*(a(4*ix-1)+dx*a(4*ix)))
    end do
    call mk_pmcub_sg(tt,4,p4,.false.,pm_work_size,pw4,'outer T',err)
    if (err /= 0) stop 6
    j=iy-lo+1; dy=lt-tt(j)
    v=p4(4*j-3)+dy*(p4(4*j-2)+dy*(p4(4*j-1)+dy*p4(4*j)))
    write(formatted,'(F8.3)') dble(v)
    read(formatted,*) rounded
    write(*,'(A,1X,I8,1X,4(ES25.16,1X),3(I8,1X),8(ES25.16,1X))') &
      'RESULT',id,dble(v),rounded,dble(lr),dble(lt),ix,iy,lo, &
      dble(p4(1)),dble(p4(5)),dble(p4(9)),dble(p4(13)), &
      dble(p4(4*j-3)),dble(p4(4*j-2)),dble(p4(4*j-1)),dble(p4(4*j))
  end do
end program outer_ferg_diagnostic
