;;; cyclone_commented.ss — 与 cyclone.ss 等价，仅为各配置项补充说明性注释。
;;; 运行算例请仍使用 test.ss -> cyclone.ss，或在本文件中将 test.ss 的 optload 改为本文件名。

(defmacro many-define lst
  (cons 'begin (map (lambda (x) (cons 'define x)) lst))
  )

(many-define
  ;;; ---------- 粒子排序 / 子步 ----------
  (NUM_MULTI_STEP_SORT 4)                    ; 多子步排序相关参数

  ;;; ---------- 网格归一化步长（前几行会被后面的同名定义覆盖，最终以 1.0 为准）----------
  (DELTA_X 3.0)
  (DELTA_Y 1.111)
  (DELTA_Z 111.1)
  (DELTA_X 1.0)                              ; 各向同性单位格距（覆盖上一组 DELTA_*）
  (DELTA_Y 1.0)
  (DELTA_Z 1.0)

  ;;; ---------- 物理常数与归一化（SI / 代码内用）----------
  (REAL_DX 1e-3)                             ; 参考空间尺度 (m)
  (REAL_MU0 (* 4 m_pi 1e-7))                 ; 真空磁导率 μ0
  (REAL_NE (* 1.e20 DELTA_X DELTA_Y DELTA_Z)) ; 参考电子数密度量级 × 元胞体积
  (REAL_ME 9.1e-31)                          ; 电子质量 (kg)
  (REAL_E 1.6e-19)                           ; 元电荷 (C)
  (REAL_C 299792458.)                        ; 光速 (m/s)

  ;;; ---------- 时间步 ----------
  (DT 0.5)
  (DELTAT DT)                                ; 与 DT 相同别名
  (REAL_DT (* REAL_C DT))                    ; c·Δt 形式的参考时间尺度

  ;;; ---------- 电荷归一化、每粒子权重与宏粒子数 ----------
  (E (* REAL_E (sqrt (/ REAL_MU0 REAL_ME REAL_DX)))) ; 归一化电荷/场相关因子
  (CONST_E_DENSITY (* REAL_NE REAL_DX REAL_DX REAL_DX)) ; 单格点总电子数（与 REAL_NE 一致）
  (EI_SCALE 1)                               ; 离子/电子宏粒子数比例缩放
  (NPG0 1024)                                ; 物种 0 每格点宏粒子数
  (NPG1 (/ NPG0 EI_SCALE))                   ; 物种 1 每格点宏粒子数
  (NPM0 (/ CONST_E_DENSITY NPG0))            ; 物种 0 单粒子权重（数密度/宏粒子数）
  (NPM1 (/ CONST_E_DENSITY NPG1))            ; 物种 1 单粒子权重

  ;;; ---------- 域块尺寸（与 Hilbert 分解相乘得到全局格点，见 main.scmc）----------
  (XMAX 4)                                   ; x 方向块内格数
  (YMAX 4)                                   ; y 方向块内格数
  (ZMAX 4)                                   ; z 方向块内格数
  (USE_SMALL_NUM_GRIDS 0)                    ; 是否使用小网格测试模式

  ;;; ---------- 进程 / 运行时 / Hilbert 曲线 ----------
  (NUM_PROCESS 0)
  (NUM_RUNTIME 1)                            ; 每 MPI 进程内计算设备/线程组数
  (NUM_MAX_RUNTIME 4)                        ; 运行时上限
  (NUM_N_HILBERT 3)                          ; Hilbert 阶数 n → len_hilbert = 2^n = 8
  (NUM_N_HILBERT_DIMENSION 3)                ; 三维 Hilbert 填充
  (HILBERT_DIR 1)                            ; 一维 Hilbert 模式下的方向（本算例为 3D Hilbert）
  (USE_REDUCE_TO_SMALL 0)                    ; 是否向粗网格归约
  (REDUCE_TO_SMALL_NUM_GROUPS 0) ;must be dividable by 2**NUM_N_HILBERT_DIMENSION
  (USE_1ST 0)                                ; 是否一阶格式相关开关

  ;;; ---------- 时间积分与输出 ----------
  (NUM_TIMESTEP 17)                          ; 总推进步数
  (NUM_DUMP_TIMESTEP 4)                      ; 每隔多少步写出场/粒子量
  (NUM_SPEC 1)                               ; 物种种类数（宏）

  ;;; ---------- 物理模块开关 ----------
  (USE_KGM 0)                                ; KGM 模块
  (USE_DM 0)                                 ; DM 模块
  (USE_TORI 1)                               ; 环向几何 / 环向相关初场
  (USE_REL 0)                                ; 相对论
  (USE_PROFILE 0)                            ; 剖面
  (USE_VLO 1)                                ; Vlasov 算子
  (USE_MLO_SMALL_PASS 0)

  ;;; ---------- 环向几何参考半径与求解容差 ----------
  (TORI_X0 1920)                             ; 环向大半径参考，用于 GET_INIT_B 等
  (TORI_SOLVE_ERR 1e-13)                     ; 环向相关求解误差阈值

  ;;; ---------- Cyclone 风格无量纲参数（与环向/ITG 等分析对接）----------
  (eta_i 4)
  (q_0 2.4)                                  ; 安全因子参考
  (shat 1.6)                                 ; 磁剪切
  (epsilon_T 0.1)                            ; 温度梯度尺度
  (epsilon_B 0.2057)                         ; 磁场扰动尺度
  (tau 1.0)                                  ; 时间尺度比

  ;;; ---------- 辅助加热 / 输出（本算例多为关闭）----------
  (USE_LHCD_INPUT 0)                         ; 低杂波驱动
  (USE_ECRH_INPUT 0)                         ; 电子回旋加热
  (USE_AVER_OUTPUT 0)                        ; 平均量输出
  (ECRH_AMPX 0) (ECRH_AMPY 0) (ECRH_AMPZ 0)   ; ECRH 幅度
  (ECRH_KY 0) (ECRH_KZ 0)                    ; ECRH 波数
  (ECRH_LOC_X0 444) (ECRH_LOC_Y0 0) (ECRH_LOC_Y1 1)
  (ECRH_LOC_Z0 200) (ECRH_LOC_Z1 248)
  (ECRH_FREQ 0.85)
  (USE_CALC_WEIGHT 0)
  (USE_NON_UNI_CACHE_DIST 0)
  (GET_NON_UNI_CACHE_DIST (lambda x 1))      ; 非均匀缓存分布：恒为 1

  ;;; ---------- 线程与负载 ----------
  (X_NUMT (arithmetic-shift 1 NUM_N_HILBERT)) ; 2^NUM_N_HILBERT，线程块划分用
  (get_thread_complexity                      ; 按 Hilbert 线索引估计线程负载
    (lambda (x)
      (define x (integer-floor x))
      (define idx (* (+ 0.5 (remainder x X_NUMT)) XMAX))
      (define idz (* (+ 0.5 (quotient x X_NUMT)) ZMAX))
      (* 1000 (+ (GET_INIT_DENSITY_DIST 0 idx 0 idz) 0.02))
      ))
  (CAL_FUN_ONE_PARA                          ; 按名字求单参函数，未绑定则告警
    (lambda (s x)
      (define s1 (string->symbol s))
      (if (symbol-binded? s1)
	((eval (string->symbol s)) x)
	(begin 
	  (write-string (multi-concat "Warning: symbol " s1 " is unbounded\n" ) current-error-port)
	  (car 0)
	  )))
    )

  (GET_VAR                                    ; 按名字读全局符号，未绑定返回 0
    (lambda (s) 
      (define s1 (string->symbol s))
      (if (symbol-binded? s1)
	(eval (string->symbol s))
	(begin 
	  ;(write-string (multi-concat "Warning: symbol " s1 " is unbounded\n" ) current-error-port)
	  0
	  ))))

  ;;; ---------- 物种质量/电荷比（归一化整数，供 GET_MASS/GET_CHARGE 使用）----------
  (M_0 1)                                    ; 物种 0 质量比分子
  (M_1 3672)                                 ; 物种 1 质量比（如离子/电子）
  (E_0 -1)                                   ; 物种 0 电荷符号
  (E_1 1)                                    ; 物种 1 电荷符号

  ;;; ---------- 检查点与 Krook 阻尼 ----------
  (USE_CHECKPOINT 0)
  (NUM_CHECKPOINT_TIMESTEP 20000)
  (KROOK_MU_FREQ 0.00)                       ; Krook 碰撞频率（0 表示关闭或未用）

  ;;; ---------- GAPSIO 与场 dump 掩模 ----------
  (GAPSIO_VERSION 2)                         ; 输出文件格式版本
  (USE_FIELD_DUMP_MASK 0)                    ; 是否按掩模选择性写出场
  (GET_FIELD_DUMP_MASK                       ; 例：仅某线程索引写出
    (lambda (x)
      (define x (integer-floor x))
      (define idx (remainder x X_NUMT))
      (if (eq? idx 2) 1 0)
      ))

  ;;; ---------- 边界条件（ABC/PEC/阻尼）----------
  (USE_NP_BOUNDARY 0)
  (USE_ABC_DIR 0)                            ; 吸收边界
  (USE_PEC_DIR 0)                            ; 理想导体
  (USE_DAMP_DIR 0)                           ; 阻尼层

  ;;; ---------- 域中点与辅助最大范围 ----------
  (ZMID (* 0.5 (arithmetic-shift 1 NUM_N_HILBERT) ZMAX))
  ;(XMID (* 0.5 (arithmetic-shift 1 NUM_N_HILBERT) XMAX))
  (XMID (/ XMAX 2))                          ; x 方向“中心”格点索引
  (ALLXMAX XMAX)
  (ALLZMAX (* (arithmetic-shift 1 NUM_N_HILBERT) ZMAX))

  ;;; ---------- 初值滤波（Krook / E / B）----------
  (GET_INIT_FILTER_KROOK                     ; x 两端若干格为 1，中间为 0
    (lambda (z y x l)
      (cond 
	((< x 5) 1)
	((> x (- ALLXMAX 5)) 1)
	(else 0))))
  (GET_INIT_FILTER_E
    (lambda (z y x l)
      1))
  (GET_INIT_FILTER_B (lambda x 1))
  (USE_FILTER 0)                             ; 总开关：是否应用上述滤波

  ;;; ---------- 电磁场与温度、密度初始化 ----------
  (USE_INIT_EB0 0)
  (USE_INIT_V0 1)                            ; 使用初速度回调
  (USE_NON_UNI_TEMPERATURE 1)                ; 非均匀温度
  (Kappa_T (* DELTA_X (/ 0.12 2.263)))       ; 温度剖面参数（与 dsc 配合，当前 GET_INIT_TEMPERATURE_DIST 未乘 dsc）
  (dsc                                       ; x 方向温度调制因子（未接入下方 GET_INIT_TEMPERATURE_DIST）
    (lambda (x) 
      (cond
	((> x XMID)
	  (exp (* 0.5 (- XMID x) Kappa_T)))
	((< x (/ XMID 2)) (exp (* (- x (/ XMID 2)) 0.5)))
	(else 1)
	)
      ))
  (GET_INIT_TEMPERATURE_DIST                 ; 各向异性温度：分量 l 对应 1/DELTA_*
    (lambda (i z y x l) 
      (* 
	(case l
	  (0 (/ 1 DELTA_X))
	  (1 (/ 1 DELTA_Y))
	  (2 (/ 1 DELTA_Z))
	  )); (dsc x)
      )
    )

  (USE_NON_UNI_DENSITY 1)
  (USE_INIT_EXT_EB 1)                        ; 使用扩展初场路径
  ;(GET_DEV_TYPE  (lambda (x) (+ x 1)))
  (GET_DEV_TYPE  (lambda (x r) 1))           ; 设备类型：恒为 1
  (GET_DEV_ID  (lambda (x r) (remainder r 8))) ; 设备 ID：r mod 8
  (GET_NPM (lambda (i) 100))                 ; 每物种 NPM 占位（与 NPM0/1 体系并存）
  (GET_NUM_LOCAL_THREAD_FROM_GLOBAL_TID (lambda x x))

  ;;; ---------- 质量、电荷、缓存长度、每物种加载宏粒子数 ----------
  (GET_MASS 
    (lambda (i) 
      (case i
	(0 (* M_0 NPM0))
	(1 (* M_1 NPM1))
	(else 1)
	)
      ))
  (GET_CHARGE 
    (lambda (i) 
      (case i
	(0 (* E_0 E NPM0))
	(1 (* E_1 E NPM1))
	(else 0)
	)
      ))
  (GET_GRID_CACHE_LEN                        ; 各物种网格缓存长度
    (lambda (i) 
      (case i
	(0 1280)
	(1 320)
	(else 0)
	) )
    
    )
  (GET_CU_CACHE_LEN 
    (lambda (i) 22240))
  (GET_INIT_LOAD                             ; 各物种每格宏粒子数
    (lambda (i) 
      (case i
	(0 NPG0)
	(1 NPG1)
	(else NPG0)
	)))
  (rmin 60)                                  ; 几何/初值用半径参数
  (rmin_d 60)
  (rnui 105)
  (rnui_d 105)
  (GET_INIT_DENSITY_DIST                     ; 均匀密度：恒 1
    (lambda (i z y x)
      1
      )
    )
  (GET_INIT_VT (lambda (i) (* 1 (case i (0 0.0438) (1 0.0007228) (else 0))))) ; 热速度初值
  (GET_INIT_E (lambda (z y x l) 0))          ; 初电场为 0

  ;;; ---------- 磁场模与环向 B 初值（经 runc 从 SI 换算到模拟单位）----------
  (gen_simulate_B 
    (lambda (x)
      (runc "x/(E*REAL_C/REAL_DX*REAL_ME/REAL_E)")
      ))
  (gen_simulate_E 
    (lambda (x)
      (runc "x/(E*REAL_C*REAL_C/REAL_DX*REAL_ME/REAL_E)")
      ))
  (B0 (gen_simulate_B 2.5))                  ; 参考磁场模
  (Bvec (vector 0 (* B0 DELTA_X DELTA_Y) 0)) ; 初场方向：主要在 y
  (GET_INIT_B                                 ; 环向几何：B ∝ 1/(x+TORI_X0)*TORI_X0
    (lambda (z y x l) 
      ;(write (list x y z l) current-error-port) (newline current-error-port)
      (/ (vector-ref Bvec l) (/ (+ x TORI_X0) TORI_X0))
      )
    )
  (GET_INIT_E0                               ; 小随机初电扰动
    (lambda (z y x l) 
      (/ (rand) 2e19)))

  ;;; ---------- 旋度算子（格点差分形式，供初场或诊断）----------
  (CURLD 
    (lambda (vA)
      (lambda (z y x l)
	(case l
	  (0 (- (- (vA z (+ y 1) x 2) (vA z y x 2)) (- (vA (+ z 1) y x 1) (vA z y x 1))))
	  (1 (- (- (vA (+ z 1) y x 0) (vA z y x 0)) (- (vA z y (+ x 1) 2) (vA z y x 2))))
	  (2 (- (- (vA z y (+ x 1) 1) (vA z y x 1)) (- (vA z (+ y 1) x 0) (vA z y x 0))))
	)
      )))
  (CURLDP
    (lambda (vA)
      (lambda (x y z l)
	(case l
	  (0 (- (- (- (vA x (- y 1) z 2) (vA x y z 2)) (- (vA x y (- z 1) 1) (vA x y z 1)))))
	  (1 (- (- (- (vA x y (- z 1) 0) (vA x y z 0)) (- (vA (- x 1) y z 2) (vA x y z 2)))))
	  (2 (- (- (- (vA (- x 1) y z 1) (vA x y z 1)) (- (vA x (- y 1) z 0) (vA x y z 0)))))
	)
      )))
  (GET_INIT_B0 (lambda x (/ (rand) 2e17)))    ; 另一路 B 小扰动

  ;;; ---------- 温度常数与初速度分量（本算例 x/z/y 均为 0）----------
  (TEMP_0 (* M_0 (pow (GET_INIT_VT 0) 2)))
  (TEMP_1 (* M_1 (pow (GET_INIT_VT 1) 2)))
  (V0X_CONST (/ TEMP_0 (* E_0 E B0 TORI_X0)))
  (V1X_CONST (/ TEMP_1 (* E_1 E B0 TORI_X0)))
  (GET_INIT_V0_x 
    (lambda (i z y x) 
      0
      )
    )
  (GET_INIT_V0_z 
    (lambda (i z y x) 
      0
      )
    )
  (CST_V0 (/ B0 (* 2 TORI_X0 CONST_E_DENSITY E)))
  (GET_INIT_V0_y 
    (lambda (i z y x) 
     0 
      )
    )
  )
