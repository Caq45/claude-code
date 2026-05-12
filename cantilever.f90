PROGRAM cantilever
!-------------------------------------------------------------------------
! 悬臂梁弹性验证 — T3-PFEM / NS-PFEM / SNS-PFEM
! Jin et al. (2021) CMAME 387:114179 Section 3.1
!
! method = 1: T3-PFEM  (标准三角形, 单元积分)
! method = 2: NS-PFEM  (节点应变光滑, 节点积分)
! method = 3: SNS-PFEM (NS-PFEM + 应变梯度稳定项)
!
! 调用 D:\OneDrive\桌面\main\ 与 D:\OneDrive\桌面\geom\ 目录下已有子程序
! VS+Intel: 编译 main_int.f90, geom_int.f90 与各 .f90 子程序文件, 再链接
!-------------------------------------------------------------------------
  USE main
  IMPLICIT NONE
  INTEGER, PARAMETER :: iwp = SELECTED_REAL_KIND(15)
  INTEGER :: i, j, k, iel, ndim, nels, neq, nlen, nn, nst, nod, nodof, ndof
  INTEGER :: nx, ny, ix, iy, method
  REAL(iwp) :: XL, YH, Emod, xnu, Pload, Iz, dx, dy
  REAL(iwp) :: x1,x2,x3,y1,y2,y3, detJ, area_e, xp, yp, uy_a, ux_a, ta, sa
  REAL(iwp) :: gpt(3), gwt(3)
  REAL(iwp) :: xc,yc, xma,yma, xmb,ymb, xs,ys, lseg, fnx,fny  ! for SNS
  INTEGER   :: lk, la, lb, nn_loc, nd_loc                     ! for SNS
  CHARACTER(LEN=15) :: argv

  ! Mesh arrays
  INTEGER, ALLOCATABLE :: g(:), g_g(:,:), g_num(:,:), kdiag(:), nf(:,:),      &
    etype(:), nconn(:), conn(:,:)
  REAL(iwp), ALLOCATABLE :: coord(:,:), der(:,:), dxy(:,:), dee(:,:),         &
    g_coord(:,:), km(:,:), kv(:), loads(:), u_total(:),                       &
    be_I(:,:,:,:), be_full(:,:)
  ! NS/SNS arrays
  INTEGER, ALLOCATABLE :: lnodes(:), cols(:)
  LOGICAL, ALLOCATABLE :: visited(:)
  REAL(iwp), ALLOCATABLE :: Ac(:), Bt(:,:), Bx(:,:), By(:,:), Kloc(:,:)

  ! Parameters
  ndim  = 2; nst   = 3; nod   = 3; nodof = 2; ndof  = nod*nodof

  ! Gauss points for edge integration
  gpt(1) = -SQRT(0.6_iwp); gwt(1) = 5.0_iwp / 9.0_iwp
  gpt(2) =  0.0_iwp;       gwt(2) = 8.0_iwp / 9.0_iwp
  gpt(3) =  SQRT(0.6_iwp); gwt(3) = 5.0_iwp / 9.0_iwp

  !-----------------------input------------------------------------------
  CALL getname(argv, nlen)
  OPEN(10, FILE=argv(1:nlen)//'.dat')
  OPEN(11, FILE=argv(1:nlen)//'.res')
  READ(10,*) method, XL, YH, nx, ny
  READ(10,*) Emod, xnu
  READ(10,*) Pload

  Iz   = YH**3 / 12.0_iwp
  dx   = XL / REAL(nx, iwp)
  dy   = YH / REAL(ny, iwp)
  nels = 2 * nx * ny
  nn   = (nx + 1) * (ny + 1)

  WRITE(*,'(A,I2,A,2F8.2,A,2I5,A,2I8)')                                      &
    ' method=',method,' L,H=',XL,YH,' nx,ny=',nx,ny,' nels,nn=',nels,nn

  !-----------------------allocate----------------------------------------
  ALLOCATE(nf(nodof,nn), g_coord(ndim,nn), g_num(nod,nels), g_g(ndof,nels),  &
    g(ndof), coord(ndim,nod), der(ndim,nod), dxy(ndim,nod), dee(nst,nst),    &
    km(ndof,ndof), etype(nels), be_I(nst, nodof, nod, nels),                 &
    be_full(nst, ndof))
  ALLOCATE(lnodes(nn), cols(2*nn), visited(nn))
  ALLOCATE(Bt(nst, 2*nn), Bx(nst, 2*nn), By(nst, 2*nn), Kloc(2*nn, 2*nn))
  etype = 1

  !-----------------------structured triangulation------------------------
  DO iy = 0, ny
    DO ix = 0, nx
      k = iy*(nx+1) + ix + 1
      g_coord(1,k) = REAL(ix,iwp)*dx
      g_coord(2,k) = -YH/2.0_iwp + REAL(iy,iwp)*dy
    END DO
  END DO
  DO iy = 0, ny-1
    DO ix = 0, nx-1
      iel = 2*(iy*nx + ix) + 1
      ! T1: SW-SE-NW
      g_num(1,iel)   = iy*(nx+1) + ix + 1
      g_num(2,iel)   = iy*(nx+1) + ix + 2
      g_num(3,iel)   = (iy+1)*(nx+1) + ix + 1
      ! T2: SE-NE-NW
      g_num(1,iel+1) = iy*(nx+1) + ix + 2
      g_num(2,iel+1) = (iy+1)*(nx+1) + ix + 2
      g_num(3,iel+1) = (iy+1)*(nx+1) + ix + 1
    END DO
  END DO

  !-----------------------BC: left edge fixed-----------------------------
  nf = 1
  DO iy = 0, ny
    nf(:, iy*(nx+1) + 1) = 0
  END DO
  neq = 0
  DO i = 1, nn
    DO j = 1, nodof
      IF (nf(j,i) /= 0) THEN
        neq = neq + 1; nf(j,i) = neq
      END IF
    END DO
  END DO
  WRITE(*,'(A,I8)') ' neq =', neq

  !-----------------------g_g, kdiag--------------------------------------
  DO iel = 1, nels
    CALL num_to_g(g_num(:,iel), nf, g_g(:,iel))
  END DO
  ALLOCATE(kdiag(neq))
  kdiag = 0
  DO iel = 1, nels
    CALL fkdiag(kdiag, g_g(:,iel))
  END DO

  ! NS/SNS: 预扩展 kdiag (必须在累计求和之前进行 fkdiag)
  IF (method == 2 .OR. method == 3) THEN
    ALLOCATE(nconn(nn), conn(nn, 8))
    nconn = 0; conn = 0
    DO iel = 1, nels
      DO k = 1, 3
        i = g_num(k, iel)
        nconn(i) = nconn(i) + 1
        conn(i, nconn(i)) = iel
      END DO
    END DO
    DO i = 1, nn
      IF (nconn(i) == 0) CYCLE
      visited = .FALSE.
      j = 0
      DO k = 1, nconn(i)
        iel = conn(i, k)
        DO ix = 1, 3
          IF (.NOT. visited(g_num(ix,iel))) THEN
            visited(g_num(ix,iel)) = .TRUE.
            j = j + 1
            lnodes(j) = g_num(ix,iel)
          END IF
        END DO
      END DO
      nn_loc = j; nd_loc = 2*nn_loc
      DO k = 1, nn_loc
        cols(2*k-1) = nf(1, lnodes(k))
        cols(2*k)   = nf(2, lnodes(k))
      END DO
      CALL fkdiag(kdiag, cols(1:nd_loc))
    END DO
  END IF

  DO i = 2, neq
    kdiag(i) = kdiag(i) + kdiag(i-1)
  END DO
  ALLOCATE(kv(kdiag(neq)), loads(0:neq), u_total(0:neq))
  WRITE(*,'(A,I10)') ' skyline =', kdiag(neq)

  !-----------------------precompute element B matrices-------------------
  DO iel = 1, nels
    x1=g_coord(1,g_num(1,iel)); y1=g_coord(2,g_num(1,iel))
    x2=g_coord(1,g_num(2,iel)); y2=g_coord(2,g_num(2,iel))
    x3=g_coord(1,g_num(3,iel)); y3=g_coord(2,g_num(3,iel))
    detJ = (x1-x2)*(y3-y2) - (y1-y2)*(x3-x2)
    der(1,1)=1.0_iwp;  der(1,2)=-1.0_iwp; der(1,3)=0.0_iwp
    der(2,1)=0.0_iwp; der(2,2)=-1.0_iwp; der(2,3)=1.0_iwp
    DO k = 1, 3
      dxy(1,k) = ( (y3-y2)*der(1,k) - (y1-y2)*der(2,k) ) / detJ
      dxy(2,k) = (-(x3-x2)*der(1,k) + (x1-x2)*der(2,k) ) / detJ
    END DO
    CALL beemat(be_full, dxy)
    DO k = 1, 3
      be_I(:, :, k, iel) = be_full(:, (2*k-1):(2*k))
    END DO
  END DO

  !-----------------------parabolic traction on right edge----------------
  loads = 0.0_iwp
  DO iy = 0, ny-1
    yp = -YH/2.0_iwp + (REAL(iy,iwp)+0.5_iwp)*dy
    DO j = 1, 3
      x1 = Pload/(2.0_iwp*Iz)*(YH**2/4.0_iwp - (yp+gpt(j)*dy/2.0_iwp)**2)
      x2 = (1.0_iwp-gpt(j))/2.0_iwp
      x3 = (1.0_iwp+gpt(j))/2.0_iwp
      IF (nf(2, iy*(nx+1)+nx+1) > 0)                                        &
        loads(nf(2, iy*(nx+1)+nx+1)) =                                       &
        loads(nf(2, iy*(nx+1)+nx+1)) - x2*x1*dy/2.0_iwp*gwt(j)
      IF (nf(2, (iy+1)*(nx+1)+nx+1) > 0)                                    &
        loads(nf(2, (iy+1)*(nx+1)+nx+1)) =                                   &
        loads(nf(2, (iy+1)*(nx+1)+nx+1)) - x3*x1*dy/2.0_iwp*gwt(j)
    END DO
  END DO
  WRITE(*,'(A,F10.3)') ' total load =', SUM(loads(2:neq:2))

  !=====================================================================
  IF (method == 1) THEN
  !=====================================================================
    !--------------- T3-PFEM: standard element stiffness -----------------
    WRITE(*,*) '>>> T3-PFEM <<<'
    CALL deemat(dee, Emod, xnu)
    kv = 0.0_iwp
    DO iel = 1, nels
      x1=g_coord(1,g_num(1,iel)); y1=g_coord(2,g_num(1,iel))
      x2=g_coord(1,g_num(2,iel)); y2=g_coord(2,g_num(2,iel))
      x3=g_coord(1,g_num(3,iel)); y3=g_coord(2,g_num(3,iel))
      area_e = ABS((x1-x2)*(y3-y2) - (y1-y2)*(x3-x2)) / 2.0_iwp
      DO k = 1, 3
        be_full(:, (2*k-1):(2*k)) = be_I(:, :, k, iel)
      END DO
      km = MATMUL(MATMUL(TRANSPOSE(be_full), dee), be_full) * area_e
      CALL fsparv(kv, km, g_g(:,iel), kdiag)
    END DO

  !=====================================================================
  ELSE
  !=====================================================================
    !--------------- NS-PFEM / SNS-PFEM ----------------------------------
    IF (method == 2) WRITE(*,*) '>>> NS-PFEM <<<'
    IF (method == 3) WRITE(*,*) '>>> SNS-PFEM <<<'

    ALLOCATE(Ac(nn))

    ! Smoothing cell areas
    Ac = 0.0_iwp
    DO iel = 1, nels
      x1=g_coord(1,g_num(1,iel)); y1=g_coord(2,g_num(1,iel))
      x2=g_coord(1,g_num(2,iel)); y2=g_coord(2,g_num(2,iel))
      x3=g_coord(1,g_num(3,iel)); y3=g_coord(2,g_num(3,iel))
      area_e = ABS((x1-x2)*(y3-y2) - (y1-y2)*(x3-x2)) / 2.0_iwp
      DO k = 1, 3
        Ac(g_num(k,iel)) = Ac(g_num(k,iel)) + area_e / 3.0_iwp
      END DO
    END DO

    CALL deemat(dee, Emod, xnu)
    kv = 0.0_iwp

    DO i = 1, nn
      IF (nconn(i) == 0) CYCLE

      ! Local node list
      visited = .FALSE.
      j = 0
      DO k = 1, nconn(i)
        iel = conn(i, k)
        DO ix = 1, 3
          IF (.NOT. visited(g_num(ix,iel))) THEN
            visited(g_num(ix,iel)) = .TRUE.
            j = j + 1
            lnodes(j) = g_num(ix,iel)
          END IF
        END DO
      END DO
      nn_loc = j
      nd_loc = 2 * nn_loc

      ! Local DOF -> global eqn mapping
      DO k = 1, nn_loc
        cols(2*k-1) = nf(1, lnodes(k))
        cols(2*k)   = nf(2, lnodes(k))
      END DO

      ! B_tilde, B_x, B_y
      Bt(1:3, 1:nd_loc) = 0.0_iwp
      Bx(1:3, 1:nd_loc) = 0.0_iwp
      By(1:3, 1:nd_loc) = 0.0_iwp

      DO k = 1, nconn(i)
        iel = conn(i, k)
        x1=g_coord(1,g_num(1,iel)); y1=g_coord(2,g_num(1,iel))
        x2=g_coord(1,g_num(2,iel)); y2=g_coord(2,g_num(2,iel))
        x3=g_coord(1,g_num(3,iel)); y3=g_coord(2,g_num(3,iel))
        area_e = ABS((x1-x2)*(y3-y2) - (y1-y2)*(x3-x2)) / 2.0_iwp

        ! B_tilde contribution
        DO j = 1, 3
          DO ix = 1, nn_loc
            IF (lnodes(ix) == g_num(j,iel)) EXIT
          END DO
          xp = area_e / (3.0_iwp * Ac(i))
          Bt(1:3, (2*ix-1):(2*ix)) =                                         &
            Bt(1:3, (2*ix-1):(2*ix)) + be_I(:,:,j,iel) * xp
        END DO

        IF (method == 3) THEN
          ! B_x, B_y via boundary integral
          lk = 0
          DO j = 1, 3
            IF (g_num(j,iel) == i) lk = j
          END DO
          la = MOD(lk, 3) + 1; lb = MOD(lk+1, 3) + 1

          x1=g_coord(1,g_num(lk,iel)); y1=g_coord(2,g_num(lk,iel))
          x2=g_coord(1,g_num(la,iel)); y2=g_coord(2,g_num(la,iel))
          x3=g_coord(1,g_num(lb,iel)); y3=g_coord(2,g_num(lb,iel))

          xc = (g_coord(1,g_num(1,iel))+g_coord(1,g_num(2,iel))              &
               +g_coord(1,g_num(3,iel))) / 3.0_iwp
          yc = (g_coord(2,g_num(1,iel))+g_coord(2,g_num(2,iel))              &
               +g_coord(2,g_num(3,iel))) / 3.0_iwp

          ! Segment: midpoint(lk,la) -> centroid
          xma = 0.5_iwp*(x1 + x2); yma = 0.5_iwp*(y1 + y2)
          xs = 0.5_iwp*(xma + xc); ys = 0.5_iwp*(yma + yc)
          lseg = SQRT((xc-xma)**2 + (yc-yma)**2)
          fnx = (yc - yma) / lseg; fny = -(xc - xma) / lseg

          DO j = 1, 3
            yp = REAL(g_num(j,iel), iwp)
            DO ix = 1, nn_loc
              IF (lnodes(ix) == INT(yp)) EXIT
            END DO
            xp = lseg / Ac(i)
            Bx(1:3, (2*ix-1):(2*ix)) =                                       &
              Bx(1:3, (2*ix-1):(2*ix)) + be_I(:,:,j,iel) * fnx * xp
            By(1:3, (2*ix-1):(2*ix)) =                                       &
              By(1:3, (2*ix-1):(2*ix)) + be_I(:,:,j,iel) * fny * xp
          END DO

          ! Segment: centroid -> midpoint(lb,lk)
          xmb = 0.5_iwp*(x3 + x1); ymb = 0.5_iwp*(y3 + y1)
          xs = 0.5_iwp*(xc + xmb); ys = 0.5_iwp*(yc + ymb)
          lseg = SQRT((xmb-xc)**2 + (ymb-yc)**2)
          fnx = (ymb - yc) / lseg; fny = -(xmb - xc) / lseg

          DO j = 1, 3
            yp = REAL(g_num(j,iel), iwp)
            DO ix = 1, nn_loc
              IF (lnodes(ix) == INT(yp)) EXIT
            END DO
            xp = lseg / Ac(i)
            Bx(1:3, (2*ix-1):(2*ix)) =                                       &
              Bx(1:3, (2*ix-1):(2*ix)) + be_I(:,:,j,iel) * fnx * xp
            By(1:3, (2*ix-1):(2*ix)) =                                       &
              By(1:3, (2*ix-1):(2*ix)) + be_I(:,:,j,iel) * fny * xp
          END DO
        END IF
      END DO

      ! K_loc
      Kloc(1:nd_loc, 1:nd_loc) = MATMUL(MATMUL(TRANSPOSE(Bt(1:3,1:nd_loc)), dee),       &
        Bt(1:3,1:nd_loc)) * Ac(i)

      IF (method == 3) THEN
        Kloc(1:nd_loc, 1:nd_loc) = Kloc(1:nd_loc, 1:nd_loc) +                               &
          (MATMUL(MATMUL(TRANSPOSE(Bx(1:3,1:nd_loc)), dee), Bx(1:3,1:nd_loc)) +     &
           MATMUL(MATMUL(TRANSPOSE(By(1:3,1:nd_loc)), dee), By(1:3,1:nd_loc)))      &
           * 2.0_iwp * Ac(i) / 3.141592653589793_iwp
      END IF

      CALL fsparv(kv, Kloc(1:nd_loc,1:nd_loc), cols(1:nd_loc), kdiag)
    END DO
    DEALLOCATE(Ac, nconn, conn)

  END IF

  !-----------------------solve-------------------------------------------
  u_total(0:neq) = loads(0:neq)
  CALL sparin(kv, kdiag)
  CALL spabac(kv, u_total, kdiag)
  u_total(0) = 0.0_iwp
  WRITE(*,'(A,E12.4)') ' max|u| =', MAXVAL(ABS(u_total(1:neq)))

  !=====================================================================
  ! deflection.dat: neutral axis at y=0
  !=====================================================================
  OPEN(12, FILE=argv(1:nlen)//'_deflection.dat')
  WRITE(12,'(A)') '# x, uy_FEM, uy_analytical'
  iy = ny / 2
  DO ix = 0, nx
    xp = REAL(ix,iwp)*dx
    i  = iy*(nx+1) + ix + 1
    uy_a = -Pload/(6.0_iwp*Emod*Iz)*((4.0_iwp+5.0_iwp*xnu)*YH**2/4.0_iwp*xp &
           + (3.0_iwp*XL - xp)*xp**2)
    IF (nf(2,i) > 0) WRITE(12,'(3E18.8)') xp, u_total(nf(2,i)), uy_a
  END DO
  CLOSE(12)

  !=====================================================================
  ! stress.dat: x=L/2 section
  !=====================================================================
  OPEN(13, FILE=argv(1:nlen)//'_stress.dat')
  WRITE(13,'(A)') '# y, sig_xx_FEM, sig_analytical, tau_xy_FEM, tau_analytical'
  xp = XL / 2.0_iwp
  ix = nx / 2
  IF (ix >= nx) ix = nx - 1
  DO iy = 0, ny-1
    iel = 2*(iy*nx + ix) + 1
    ! sigma = D * B * u  at element centroid
    DO k = 1, 3
      be_full(:, (2*k-1):(2*k)) = be_I(:, :, k, iel)
    END DO
    CALL deemat(dee, Emod, xnu)
    be_full = MATMUL(dee, be_full)
    x1 = DOT_PRODUCT(be_full(1,:), u_total(g_g(:,iel)))
    x2 = DOT_PRODUCT(be_full(3,:), u_total(g_g(:,iel)))
    yp = SUM(g_coord(2, g_num(:,iel))) / 3.0_iwp
    ta = -Pload/(2.0_iwp*Iz)*(YH**2/4.0_iwp - yp**2)
    sa = Pload*(XL - xp)*yp/Iz
    WRITE(13,'(5E18.8)') yp, x1, sa, x2, ta
  END DO
  CLOSE(13)

  !=====================================================================
  ! tip_disp.dat
  !=====================================================================
  OPEN(14, FILE=argv(1:nlen)//'_tip_disp.dat')
  WRITE(14,'(A)') '# y, ux_FEM, ux_analytical, uy_FEM, uy_analytical'
  DO iy = 0, ny
    yp = -YH/2.0_iwp + REAL(iy,iwp)*dy
    i  = iy*(nx+1) + nx + 1
    ux_a = Pload*yp/(6.0_iwp*Emod*Iz)*((6.0_iwp*XL-3.0_iwp*XL)*XL          &
           + (2.0_iwp+xnu)*(yp**2 - YH**2/4.0_iwp))
    uy_a = -Pload/(6.0_iwp*Emod*Iz)*(3.0_iwp*xnu*yp**2*(XL-XL)              &
           + (4.0_iwp+5.0_iwp*xnu)*YH**2/4.0_iwp*XL                          &
           + (3.0_iwp*XL-XL)*XL**2)
    IF (nf(1,i)>0 .AND. nf(2,i)>0) WRITE(14,'(5E18.8)') yp,                  &
      u_total(nf(1,i)), ux_a, u_total(nf(2,i)), uy_a
  END DO
  CLOSE(14)

  !=====================================================================
  ! mesh_def.dat
  !=====================================================================
  OPEN(15, FILE=argv(1:nlen)//'_mesh_def.dat')
  WRITE(15,*) nn, nels
  DO i = 1, nn
    x1=0.0_iwp; y1=0.0_iwp
    IF (nf(1,i)>0) x1=u_total(nf(1,i))
    IF (nf(2,i)>0) y1=u_total(nf(2,i))
    WRITE(15,'(4E18.8)') g_coord(1,i), g_coord(2,i), x1, y1
  END DO
  DO iel = 1, nels
    WRITE(15,'(3I8)') g_num(:, iel)
  END DO
  CLOSE(15)

  DEALLOCATE(nf, g_coord, g_num, g_g, g, coord, der, dxy, dee, km,            &
    kdiag, kv, loads, u_total, etype, be_I, be_full,                           &
    lnodes, cols, visited, Bt, Bx, By, Kloc)
  WRITE(*,*) 'All output files written.'
END PROGRAM cantilever
