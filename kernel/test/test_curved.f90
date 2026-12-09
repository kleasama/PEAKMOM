! Curved entry (handbook chapter 12): flat 6-node far and touching pairs against the
! planar entry (RWG; far also caller tables of order 1 to 3); curved far and touching
! pairs against the prototype curved/ (literals from validation/curved_reference.py);
! forced order against the frozen order; reciprocity; classes; frozen orders; status.
! Near pairs: prototype, flat input against the planar entry, reciprocity, orders, static
! moments against a composite rule, curvature limit.  Skew triangles and narrow wedges;
! touching pairs at |k| diameter 16; touching routes of degree 1 to 3 against literals.
! Runs the checks named on the command line.

program test_curved
! Constants
  use, intrinsic :: iso_c_binding, only: c_loc, c_null_ptr, c_ptr, c_double, &
       c_double_complex
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
  use pm_kinds, only: dp
! Interfaces
  use pm_geom, only: cross3
  use pm_quadrature, only: pm_gauss_1d
  use pm_cnear, only: pm_cnear_static, pm_cnear_nd, pm_cnear_gmax
  use pm_api, only: peakmom_eval_tested_pair, peakmom_eval_tested_pair_curved
  use pm_curved, only: pm_cfamily, pm_cfamily_set, pm_cclassify, pm_cfar_degree, &
       pm_ctouch_order, pm_ctested_pair, pm_ckind_far, pm_ckind_vertex, pm_ckind_edge, &
       pm_ckind_self, pm_ckind_near, pm_cnear_order, pm_cfast_far, pm_cfast_touch, &
       pm_cfamily_rotate
  use test_common, only: vt, vs, unit, k, check, rel, blocks, run_checks

  implicit none

! Constant definitions
! Mid-node shift along the chord normal: test, source triangle.
  real(dp), parameter :: bulge(2) = [0.08_dp, -0.06_dp]
  complex(dp), parameter :: kc = (1.5_dp, 0.3_dp)
! Flat checks: curved order, planar order, bound.
  integer, parameter :: cord(2) = [0, 14], pord(2) = [0, 32]
  real(dp), parameter :: bound(2) = [1.0e-6_dp, 1.0e-11_dp]
! Far corpus pairs (test, source nodes) with k: r 2.7, kd 0.99; r 4.7, kd 0.99, complex k;
! r 0.3, kd 12; r 4.8, kd 3, complex k, rotated source.  At the frozen rule each block is
! within 3e-7 of the reference; one rule degree lower: above 1e-6.
  real(dp), parameter :: fx(3, 6, 2, 4) = reshape([ &
       1.0227979_dp, 0.69976092_dp, 0.0_dp, 0.702105_dp, 0.069000781_dp, 0.0_dp, &
       0.02346421_dp, 0.66326155_dp, 0.0_dp, 0.34692667_dp, 0.38001737_dp, &
       -0.12117062_dp, 0.54321668_dp, 0.68224483_dp, -0.15166852_dp, 0.86450414_dp, &
       0.38841822_dp, -0.072458804_dp, 3.058585_dp, 2.472438_dp, -0.19479276_dp, &
       2.4646545_dp, 3.1473063_dp, -0.19479276_dp, 3.1535525_dp, 3.4422758_dp, &
       -0.19479276_dp, 2.8164996_dp, 3.2979578_dp, -0.19479276_dp, 3.1049546_dp, &
       2.9459786_dp, -0.19479276_dp, 2.7463223_dp, 2.8272542_dp, -0.19479276_dp, &
       0.48791679_dp, 0.39010866_dp, 0.0_dp, 0.92968989_dp, 1.2872355_dp, 0.0_dp, &
       1.3239755_dp, 0.37009537_dp, 0.0_dp, 1.116504_dp, 0.85269079_dp, 0.10874007_dp, &
       0.92857891_dp, 0.37956024_dp, 0.075210541_dp, 0.70782771_dp, 0.83669081_dp, &
       -0.10912879_dp, 3.9650168_dp, 3.2683573_dp, -4.2184444_dp, 3.7852984_dp, &
       3.2588044_dp, -4.5850179_dp, 3.3323884_dp, 3.4126956_dp, -4.1301192_dp, &
       3.5738036_dp, 3.3742758_dp, -4.3692578_dp, 3.6696929_dp, 3.3777064_dp, &
       -4.181207_dp, 3.879465_dp, 3.2790607_dp, -4.4015467_dp, 0.81189017_dp, &
       1.4549121_dp, 0.0_dp, 1.4444818_dp, 2.0282117_dp, 0.0_dp, 0.44466767_dp, &
       2.0474893_dp, 0.0_dp, 0.9513185_dp, 2.0377205_dp, 0.15166852_dp, 0.62199155_dp, &
       1.7613465_dp, 0.070241026_dp, 1.1203337_dp, 1.7344456_dp, 0.10766874_dp, &
       1.2885581_dp, 1.6901491_dp, 0.3581305_dp, 0.84481415_dp, 2.1930816_dp, &
       0.64475994_dp, 1.1993455_dp, 2.0034102_dp, 0.57663595_dp, 1.0203787_dp, &
       2.1089719_dp, 0.60023714_dp, 1.2436132_dp, 1.8636566_dp, 0.46325138_dp, &
       1.0726554_dp, 1.97125_dp, 0.46622209_dp, 0.0031317994_dp, 0.35814752_dp, 0.0_dp, &
       0.7917105_dp, 0.97308136_dp, 0.0_dp, 0.78781412_dp, 0.055824005_dp, 0.0_dp, &
       0.78971449_dp, 0.50319404_dp, -0.026379995_dp, 0.40633341_dp, 0.20280143_dp, &
       0.022159061_dp, 0.38944131_dp, 0.65939176_dp, -0.031373033_dp, -2.0479728_dp, &
       5.4087954_dp, -0.11898635_dp, -2.5292746_dp, 5.5920398_dp, -0.11898635_dp, &
       -1.7677558_dp, 5.9203102_dp, -0.11898635_dp, -2.1321295_dp, 5.7632384_dp, &
       -0.20948251_dp, -1.912654_dp, 5.6558096_dp, -0.075297323_dp, -2.2861755_dp, &
       5.4994855_dp, -0.085092552_dp &
       ], [3, 6, 2, 4])
  complex(dp), parameter :: fk(4) = [ &
       (0.99_dp, 0.0_dp), (0.96761638_dp, 0.20932879_dp), (12.0_dp, 0.0_dp), &
       (2.8999036_dp, 0.76847828_dp)]
! Prototype blocks L, nL, K, nK (3, 3) at k = 3 and k = kc.
  complex(dp), parameter :: ref(3, 3, 4, 2) = reshape([ &
       (-2.818497122458e-03_dp, -7.508133248407e-04_dp), &
       (-6.875004387151e-03_dp, -8.804575476193e-03_dp), &
       (-7.036576393711e-03_dp, -7.626375867088e-03_dp), &
       (-1.160379599244e-02_dp, -5.558032499955e-03_dp), &
       (-2.758315944610e-03_dp, -1.508004283141e-03_dp), &
       (-2.847127877116e-03_dp, -1.746742265249e-03_dp), &
       (-5.724073185256e-03_dp, -3.084747844995e-03_dp), &
       (-5.823277249644e-03_dp, -5.999234844564e-03_dp), &
       (-4.311359139545e-03_dp, -4.380301341203e-03_dp), &
       (-2.601471603182e-03_dp, 1.505802316971e-03_dp), &
       (-6.031709560462e-03_dp, -1.752962736523e-03_dp), &
       (8.311219995130e-03_dp, -1.484999787269e-03_dp), &
       (-2.127702255726e-03_dp, 3.101426597781e-03_dp), &
       (2.329314783106e-03_dp, 5.250511673231e-03_dp), &
       (-1.649705673564e-03_dp, -5.540693115537e-03_dp), &
       (-3.682431405212e-03_dp, 1.802703034628e-03_dp), &
       (-2.809905890861e-03_dp, 2.029400805103e-03_dp), &
       (4.964939810302e-03_dp, -3.391163347624e-03_dp), &
       (-1.301546696252e-03_dp, -1.248383851614e-03_dp), &
       (-2.311386311018e-03_dp, -3.019886665549e-03_dp), &
       (3.746930149809e-03_dp, 2.703312438524e-03_dp), &
       (-1.475498006490e-03_dp, -7.821836410451e-04_dp), &
       (-5.917286768905e-05_dp, 2.207847547890e-04_dp), &
       (1.358141366682e-03_dp, 1.052035166504e-03_dp), &
       (1.444556128305e-03_dp, 2.302189743410e-03_dp), &
       (2.195381131836e-03_dp, 2.948060424185e-03_dp), &
       (-3.551850905640e-03_dp, -3.863933948897e-03_dp), &
       (-4.142128046250e-03_dp, -2.502048607186e-03_dp), &
       (2.084046172251e-03_dp, 2.815390379110e-03_dp), &
       (-2.632056661147e-04_dp, 1.622393996671e-03_dp), &
       (-8.220619793521e-04_dp, 5.974546455050e-05_dp), &
       (1.597985402121e-03_dp, 1.564396958199e-03_dp), &
       (-9.383491615011e-04_dp, -1.361671025151e-04_dp), &
       (4.155983824188e-03_dp, 2.885287940816e-03_dp), &
       (-1.878187623664e-03_dp, -4.308338900447e-03_dp), &
       (5.973515659308e-04_dp, -1.115335857944e-03_dp), &
       (6.404431881173e-03_dp, -6.168625451733e-03_dp), &
       (8.849359784522e-03_dp, -6.126589131055e-03_dp), &
       (8.478414549508e-03_dp, -6.093552677758e-03_dp), &
       (7.508484314635e-03_dp, -5.465273215261e-03_dp), &
       (4.676727264281e-03_dp, -4.174276928288e-03_dp), &
       (4.698903975341e-03_dp, -4.107630330130e-03_dp), &
       (6.978514489437e-03_dp, -5.963176585003e-03_dp), &
       (7.533263977942e-03_dp, -5.633156855985e-03_dp), &
       (6.676619722455e-03_dp, -5.355154497553e-03_dp), &
       (-4.154889597768e-04_dp, -2.236800621155e-03_dp), &
       (8.876260877776e-04_dp, -2.986751388556e-03_dp), &
       (-1.427456092448e-04_dp, 5.291743382092e-03_dp), &
       (-5.195035394990e-04_dp, -1.768675927767e-03_dp), &
       (-1.953202516324e-03_dp, -1.492782744405e-03_dp), &
       (2.581551392698e-03_dp, 2.707846795078e-03_dp), &
       (-1.042218603350e-04_dp, -2.305634428945e-03_dp), &
       (-4.896765123779e-04_dp, -2.532819489876e-03_dp), &
       (8.943473510251e-04_dp, 4.522668464702e-03_dp), &
       (5.045625196418e-04_dp, -2.773286625633e-05_dp), &
       (1.177914577514e-03_dp, -1.979855297633e-06_dp), &
       (-1.531135829212e-03_dp, 2.277544599945e-04_dp), &
       (4.774705126237e-04_dp, -9.828243340505e-05_dp), &
       (-1.266211590124e-05_dp, -2.803697199064e-05_dp), &
       (-5.503773198316e-04_dp, 7.847807579326e-05_dp), &
       (-7.721100915630e-04_dp, -4.432254011978e-05_dp), &
       (-1.129645406974e-03_dp, -7.732743270051e-06_dp), &
       (1.800019335805e-03_dp, -9.844362858046e-05_dp), &
       (1.572902925079e-03_dp, -2.926518451963e-04_dp), &
       (-1.071376594944e-03_dp, -9.344713485754e-06_dp), &
       (-2.897853607473e-04_dp, -1.809854044151e-04_dp), &
       (2.436851123267e-04_dp, -1.194906911888e-04_dp), &
       (-6.475649684918e-04_dp, 4.380524137935e-05_dp), &
       (2.599098480184e-04_dp, -1.032825227556e-04_dp), &
       (-1.645631008461e-03_dp, 2.529789261518e-04_dp), &
       (1.431176786442e-03_dp, 1.616316086089e-04_dp), &
       (1.381418918448e-04_dp, 1.757938978673e-04_dp)], [3, 3, 4, 2])
! Touching checks: nodes of three triangles on a curved surface (1, 2 share an edge; 1, 3
! a vertex) and the prototype blocks of the pairs (1, 1), (1, 2), (1, 3) at k = kc.
  real(dp), parameter :: xc(3, 6, 3) = reshape([ &
       0.000000000000000e+00_dp, 0.000000000000000e+00_dp, 0.000000000000000e+00_dp, &
       1.000000000000000e+00_dp, 0.000000000000000e+00_dp, 3.500000000000000e-01_dp, &
       3.000000000000000e-01_dp, 9.000000000000000e-01_dp, 2.142500000000000e-01_dp, &
       6.500000000000000e-01_dp, 4.500000000000000e-01_dp, 4.231874999999999e-01_dp, &
       1.500000000000000e-01_dp, 4.500000000000000e-01_dp, 1.481875000000000e-01_dp, &
       5.000000000000000e-01_dp, 0.000000000000000e+00_dp, 2.375000000000000e-01_dp, &
       1.000000000000000e+00_dp, 0.000000000000000e+00_dp, 3.500000000000000e-01_dp, &
       1.200000000000000e+00_dp, 9.000000000000000e-01_dp, 3.017499999999999e-01_dp, &
       3.000000000000000e-01_dp, 9.000000000000000e-01_dp, 2.142500000000000e-01_dp, &
       7.500000000000000e-01_dp, 9.000000000000000e-01_dp, 5.403749999999999e-01_dp, &
       6.500000000000000e-01_dp, 4.500000000000000e-01_dp, 4.231874999999999e-01_dp, &
       1.100000000000000e+00_dp, 4.500000000000000e-01_dp, 6.638124999999999e-01_dp, &
       0.000000000000000e+00_dp, 0.000000000000000e+00_dp, 0.000000000000000e+00_dp, &
       -7.000000000000000e-01_dp, 6.000000000000000e-01_dp, 3.855000000000000e-01_dp, &
       -5.000000000000000e-01_dp, -6.000000000000000e-01_dp, 2.255000000000000e-01_dp, &
       -6.000000000000000e-01_dp, 0.000000000000000e+00_dp, 3.955000000000000e-01_dp, &
       -2.500000000000000e-01_dp, -3.000000000000000e-01_dp, 1.441250000000000e-01_dp, &
       -3.500000000000000e-01_dp, 3.000000000000000e-01_dp, 2.391250000000000e-01_dp &
       ], [3, 6, 3])
  complex(dp), parameter :: reft(3, 3, 4, 3) = reshape([ &
       (-1.192181224523e-02_dp, 1.990248822899e-01_dp), &
       (-4.451630021797e-02_dp, 2.249454058095e-01_dp), &
       (-4.377486993586e-02_dp, 2.373796109033e-01_dp), &
       (-4.451630021797e-02_dp, 2.249454058095e-01_dp), &
       (4.668979886080e-04_dp, 1.275581110183e-01_dp), &
       (-4.209673476813e-02_dp, 2.096747409564e-01_dp), &
       (-4.377486993586e-02_dp, 2.373796109033e-01_dp), &
       (-4.209673476813e-02_dp, 2.096747409564e-01_dp), &
       (-5.856881444952e-03_dp, 1.622446369585e-01_dp), &
       (1.155078892601e-04_dp, 4.751626663958e-04_dp), &
       (-2.251779737477e-02_dp, 2.859932371285e-02_dp), &
       (2.385796301723e-02_dp, -3.053982562138e-02_dp), &
       (2.116710978888e-02_dp, -3.500774716071e-02_dp), &
       (-5.565416939310e-04_dp, -6.250602449069e-03_dp), &
       (-2.056585879497e-02_dp, 4.062022246788e-02_dp), &
       (-2.245676797043e-02_dp, 3.829193406660e-02_dp), &
       (2.055400952666e-02_dp, -4.086123465763e-02_dp), &
       (6.295984704688e-04_dp, 7.157604835679e-03_dp), &
       (1.571662183837e-03_dp, 1.330855282810e-04_dp), &
       (-5.038756065216e-03_dp, -4.075103734231e-04_dp), &
       (4.563571676059e-03_dp, 3.512088636392e-04_dp), &
       (-5.038756065216e-03_dp, -4.075103734231e-04_dp), &
       (5.248610130325e-03_dp, 3.808550676294e-04_dp), &
       (4.459976655979e-04_dp, 7.157096790526e-05_dp), &
       (4.563571676059e-03_dp, 3.512088636392e-04_dp), &
       (4.459976655979e-04_dp, 7.157096790526e-05_dp), &
       (-6.149458454862e-03_dp, -5.408865073686e-04_dp), &
       (-5.928239824201e-03_dp, -5.705439814376e-04_dp), &
       (1.165532649731e-03_dp, -4.606240229457e-05_dp), &
       (2.727185322566e-03_dp, 1.029389368255e-04_dp), &
       (1.652877101769e-03_dp, 2.195724895072e-05_dp), &
       (2.822605288489e-03_dp, 1.689668853575e-04_dp), &
       (-6.368477042363e-03_dp, -5.755783552762e-04_dp), &
       (3.705447659032e-03_dp, 2.585390873216e-04_dp), &
       (-6.830854241206e-03_dp, -6.683966843128e-04_dp), &
       (2.467084459848e-03_dp, 7.683626348393e-05_dp), &
       (-4.133445699170e-02_dp, 5.953193038715e-02_dp), &
       (-2.634410407633e-02_dp, 4.418190757528e-02_dp), &
       (-5.262924228550e-02_dp, 6.320829302690e-02_dp), &
       (-7.305348780923e-02_dp, 9.208746586553e-02_dp), &
       (-3.855775585107e-02_dp, 5.996548077612e-02_dp), &
       (-4.432666824759e-02_dp, 6.756927682599e-02_dp), &
       (-3.894324899547e-02_dp, 5.845276838390e-02_dp), &
       (-5.011063985156e-02_dp, 5.924417147757e-02_dp), &
       (-3.171983360128e-02_dp, 5.024840921258e-02_dp), &
       (1.301033221031e-02_dp, -1.614134451162e-02_dp), &
       (-6.678966108207e-03_dp, 5.704493124258e-02_dp), &
       (-4.137210847879e-03_dp, -5.538741936560e-02_dp), &
       (-1.713313688011e-03_dp, -7.192046464282e-03_dp), &
       (1.671677308243e-02_dp, 5.745172502092e-02_dp), &
       (-1.754800204258e-02_dp, -5.888844642985e-02_dp), &
       (-1.319043554892e-02_dp, 3.057483578054e-03_dp), &
       (2.890933008433e-03_dp, 5.483809571058e-02_dp), &
       (7.166095086181e-03_dp, -6.073945264344e-02_dp), &
       (-8.507301221782e-03_dp, -1.080746788234e-03_dp), &
       (4.266736906308e-03_dp, 1.471683195400e-03_dp), &
       (-3.847992565424e-03_dp, -1.661336536846e-03_dp), &
       (-7.421451692128e-04_dp, 1.372815332275e-04_dp), &
       (6.658778031333e-03_dp, 2.472997028325e-04_dp), &
       (-8.039978637330e-03_dp, -3.867235646972e-04_dp), &
       (8.160323105373e-03_dp, 8.751404543623e-04_dp), &
       (2.290333889182e-03_dp, 1.268032301019e-03_dp), &
       (-2.819213593778e-03_dp, -1.173097970316e-03_dp), &
       (4.415996536198e-03_dp, 1.430021133345e-03_dp), &
       (3.408319810805e-03_dp, -6.047813463184e-04_dp), &
       (-6.828580202655e-03_dp, -1.665318094801e-03_dp), &
       (9.593021243071e-03_dp, 1.051386989816e-04_dp), &
       (-2.890116968901e-03_dp, -6.026593853903e-04_dp), &
       (-2.068474707739e-03_dp, -3.088656859676e-04_dp), &
       (4.254836941535e-03_dp, 1.194988343764e-03_dp), &
       (-5.856588741704e-03_dp, -1.521201057566e-03_dp), &
       (4.936875086830e-03_dp, -2.833788348014e-04_dp), &
       (-5.603060456023e-02_dp, 2.725302711853e-02_dp), &
       (-3.950384460837e-02_dp, 2.333528689145e-02_dp), &
       (-5.048869287936e-02_dp, 2.551283424992e-02_dp), &
       (-3.709035124833e-02_dp, 1.853906915536e-02_dp), &
       (-3.521683944177e-02_dp, 1.646249798692e-02_dp), &
       (-2.323551035996e-02_dp, 1.631551585475e-02_dp), &
       (-3.700229036125e-02_dp, 2.252865548929e-02_dp), &
       (-3.332679714360e-02_dp, 1.982141587637e-02_dp), &
       (-4.880133044797e-02_dp, 2.250703739844e-02_dp), &
       (5.582000283351e-03_dp, -6.446025993475e-03_dp), &
       (7.417234451925e-03_dp, -2.243903764786e-02_dp), &
       (-1.371151012903e-02_dp, 3.178511096245e-02_dp), &
       (-5.996808863757e-03_dp, -4.685799442467e-03_dp), &
       (1.205596744575e-02_dp, -1.683942772997e-02_dp), &
       (-3.843191330343e-03_dp, 1.958846993501e-02_dp), &
       (8.208984189718e-03_dp, -5.036268280549e-03_dp), &
       (-4.814277357766e-03_dp, -1.661156360410e-02_dp), &
       (-5.512971689405e-03_dp, 2.631748909541e-02_dp), &
       (-4.533465227556e-05_dp, -2.487104197278e-05_dp), &
       (5.133984585650e-03_dp, 2.813458073913e-03_dp), &
       (-3.600863530411e-03_dp, -2.334726431857e-03_dp), &
       (2.411434814165e-03_dp, 1.505668538636e-03_dp), &
       (-1.032778071897e-02_dp, -4.084005445767e-03_dp), &
       (1.918301692888e-03_dp, 1.044858870223e-03_dp), &
       (-3.842012794459e-03_dp, -2.215546208805e-03_dp), &
       (4.437594858429e-03_dp, 1.753425748836e-03_dp), &
       (5.681754489886e-03_dp, 2.090802551842e-03_dp), &
       (4.921149788249e-03_dp, 3.383261686248e-03_dp), &
       (-1.918508471915e-03_dp, -7.824184685152e-04_dp), &
       (-2.251317064932e-03_dp, -7.309512075441e-04_dp), &
       (-5.398718164890e-03_dp, -2.839384100410e-03_dp), &
       (5.271362952389e-04_dp, -5.026756861284e-04_dp), &
       (7.713280806205e-03_dp, 2.774529065292e-03_dp), &
       (-1.240159249024e-03_dp, -7.213222754284e-04_dp), &
       (5.812824273793e-03_dp, 2.308827209443e-03_dp), &
       (-5.074360512695e-03_dp, -2.690136661630e-03_dp)], [3, 3, 4, 3])
! Near pair: source = test triangle moved by near_shift; mid-node shifts near_bulge.
  real(dp), parameter :: near_shift(3) = [0.1_dp, 0.05_dp, 0.2_dp]
  real(dp), parameter :: near_bulge(2) = [0.08_dp, 0.06_dp]
! Prototype blocks L, nL, K, nK (3, 3) of the near pair at k = kc, frozen orders.
  complex(dp), parameter :: refn(3, 3, 4) = reshape([ &
       (-3.185202001987e-02_dp, 1.220055686464e-01_dp), &
       (-7.077430581257e-02_dp, 1.561633776624e-01_dp), &
       (-7.024999302614e-02_dp, 1.534295867636e-01_dp), &
       (-7.236609321646e-02_dp, 1.604478207910e-01_dp), &
       (-2.639380066814e-02_dp, 1.083116125117e-01_dp), &
       (-7.039765929991e-02_dp, 1.510099423098e-01_dp), &
       (-7.221538129200e-02_dp, 1.586532731051e-01_dp), &
       (-7.078936576363e-02_dp, 1.520003153430e-01_dp), &
       (-2.399937199606e-02_dp, 1.022624665064e-01_dp), &
       (-2.151802901121e-04_dp, -2.404681922939e-03_dp), &
       (-2.461046453132e-02_dp, 5.030043062308e-02_dp), &
       (2.405734952251e-02_dp, -4.585926533867e-02_dp), &
       (2.642560915335e-02_dp, -3.033883955188e-02_dp), &
       (1.902063280726e-03_dp, 2.134025620769e-02_dp), &
       (-2.506264139415e-02_dp, 4.234712693704e-03_dp), &
       (-2.598912077200e-02_dp, 2.446603277502e-02_dp), &
       (2.533508537255e-02_dp, -1.728413106709e-03_dp), &
       (-1.570205893173e-03_dp, -1.794409610819e-02_dp), &
       (1.314727860293e-03_dp, 4.148326193989e-05_dp), &
       (5.058960115302e-02_dp, 3.433016061646e-03_dp), &
       (-4.865036616401e-02_dp, -3.292010271235e-03_dp), &
       (-5.825778503760e-02_dp, -3.640221124733e-03_dp), &
       (-8.233852169160e-03_dp, -2.198942158433e-04_dp), &
       (5.219625752795e-02_dp, 2.943112496528e-03_dp), &
       (5.698181701701e-02_dp, 3.516722435429e-03_dp), &
       (-5.316983123533e-02_dp, -2.963093070490e-03_dp), &
       (6.599664302587e-03_dp, 1.723287675599e-04_dp), &
       (6.790199704899e-02_dp, 3.970245350816e-03_dp), &
       (-1.511749779302e-02_dp, -1.605357078792e-03_dp), &
       (-1.622257830536e-02_dp, -1.727346033530e-03_dp), &
       (-2.664017710351e-02_dp, -1.759896779808e-03_dp), &
       (7.007196464610e-02_dp, 3.798178489880e-03_dp), &
       (-2.528074853634e-02_dp, -2.151760840746e-03_dp), &
       (-3.002961247182e-02_dp, -1.923685292994e-03_dp), &
       (-2.770664209215e-02_dp, -2.194984973328e-03_dp), &
       (6.892320614735e-02_dp, 3.728102205427e-03_dp)], [3, 3, 4])
! Touching routes (touch_paths): checksums sum_ab z (a, b) (a + 0.37 b) of the four
! blocks at k = kc, order 9, of the route before the constant side left the sums and
! before vertex pairs kept the rows of the other side.  Runs: self, self with permuted
! source nodes, edge, vertex; self, edge, vertex with rotated source.
  complex(dp), parameter :: tpath(4, 7, 3) = reshape([ &
       (3.493950458479e-01_dp, -5.857495719068e-01_dp), &
       (2.202792856546e-02_dp, -1.311758723948e-01_dp), &
       (-4.472865494289e-02_dp, -9.033164806399e-03_dp), &
       (8.211159820137e-02_dp, 8.232800439337e-03_dp), &
       (-1.567554266005e-01_dp, 2.078902537967e-01_dp), &
       (2.283476231385e-01_dp, 8.098766122204e-02_dp), &
       (9.122945610073e-02_dp, 6.984344029615e-03_dp), &
       (-6.998907224638e-03_dp, -1.538659903031e-04_dp), &
       (6.332523244227e-02_dp, -2.500567756201e-02_dp), &
       (1.723944681937e-01_dp, 1.114774047653e-01_dp), &
       (-8.498754052926e-03_dp, -1.293234849810e-02_dp), &
       (-2.214993542034e-02_dp, -4.768493134615e-03_dp), &
       (-1.365750716775e-01_dp, 3.793250372917e-02_dp), &
       (7.528751883992e-02_dp, -1.102023158746e-01_dp), &
       (-1.043595741977e-01_dp, -1.063669826106e-02_dp), &
       (-6.712122165079e-02_dp, -3.979432273613e-02_dp), &
       (-6.964893564433e-02_dp, 2.431174158772e-01_dp), &
       (4.285685764974e-01_dp, -7.832974742701e-02_dp), &
       (7.842869478585e-02_dp, 7.656215592457e-03_dp), &
       (1.424695735646e-02_dp, 3.950449712534e-03_dp), &
       (-2.031366422394e-01_dp, 1.281786692043e-01_dp), &
       (3.343650457398e-02_dp, 6.487707861105e-01_dp), &
       (1.466733091878e-02_dp, -3.110644319356e-03_dp), &
       (-2.531470691531e-02_dp, -1.456312372039e-03_dp), &
       (-8.488613807643e-02_dp, 7.930017026438e-02_dp), &
       (4.752775464268e-03_dp, -2.165179507982e-01_dp), &
       (-6.864849538719e-02_dp, -3.729579795248e-02_dp), &
       (5.360553618488e-02_dp, 4.214783201708e-04_dp), &
       (3.017509800492e-01_dp, -8.667409586185e-01_dp), &
       (5.371595279170e-02_dp, 4.578370509826e-02_dp), &
       (2.533626394271e-02_dp, -1.600750803393e-03_dp), &
       (-3.174394136721e-02_dp, 4.776859705091e-03_dp), &
       (-8.433490421827e-02_dp, 7.990655466430e-02_dp), &
       (3.113855184357e-02_dp, -3.292028319725e-03_dp), &
       (6.346399487462e-02_dp, 2.518150559969e-03_dp), &
       (5.288436354074e-02_dp, 2.153040912043e-03_dp), &
       (4.976714993857e-02_dp, -8.034508032194e-02_dp), &
       (9.111776255638e-02_dp, 9.242675385414e-03_dp), &
       (2.948561771996e-02_dp, -6.202441119599e-03_dp), &
       (4.286426188896e-02_dp, 8.186502263075e-03_dp), &
       (-5.292564676807e-02_dp, 2.415805112155e-02_dp), &
       (-5.014084469745e-03_dp, -1.348009401732e-02_dp), &
       (1.027342534045e-01_dp, 4.326417979256e-02_dp), &
       (6.934394865215e-02_dp, -2.929773365082e-03_dp), &
       (-3.665468037361e-02_dp, 1.588279833280e-01_dp), &
       (7.172805181162e-01_dp, 2.021601170434e+00_dp), &
       (-3.667465185023e-02_dp, 4.101092755680e-03_dp), &
       (-9.264667663418e-02_dp, -7.175474795234e-03_dp), &
       (-7.074869091555e-02_dp, -1.985802214801e-02_dp), &
       (9.468715202102e-02_dp, -3.893799383803e-02_dp), &
       (-6.712204931923e-02_dp, -1.973534930840e-04_dp), &
       (-6.636306383228e-02_dp, -1.727447203897e-02_dp), &
       (-5.347020024583e-02_dp, 1.391036574142e-01_dp), &
       (-2.533359968533e-01_dp, 6.845356881010e-01_dp), &
       (1.004767355576e-01_dp, 4.899185166806e-03_dp), &
       (-2.134699112653e-02_dp, -1.169296993914e-02_dp), &
       (3.171642032497e-01_dp, -1.101792568396e+00_dp), &
       (2.874461830022e-02_dp, 5.336005090179e-01_dp), &
       (4.574893866669e-03_dp, -9.579548299287e-03_dp), &
       (-6.139455771710e-02_dp, 1.018270143447e-02_dp), &
       (7.165831846780e-02_dp, -2.488411176947e-01_dp), &
       (1.837503663482e-02_dp, 8.715615432457e-01_dp), &
       (7.997367326603e-03_dp, -1.171979015600e-02_dp), &
       (1.488080964104e-01_dp, 1.576366423933e-02_dp), &
       (2.581187437752e-04_dp, 6.188942738419e-02_dp), &
       (6.438904000685e-02_dp, -3.579668365740e-02_dp), &
       (-5.576939208863e-02_dp, -1.151179970558e-02_dp), &
       (5.936790952605e-02_dp, 1.921431542356e-02_dp), &
       (-1.416045434951e-02_dp, -6.351771311969e-03_dp), &
       (-2.508855976220e-03_dp, 3.181562595579e-02_dp), &
       (6.699682330974e-03_dp, 9.041763262508e-03_dp), &
       (-3.247755972645e-02_dp, -8.458087185456e-03_dp), &
       (2.015776183921e-02_dp, 5.031247792686e-01_dp), &
       (1.874657434003e+00_dp, 8.043205416116e+00_dp), &
       (-4.840154233509e-02_dp, 1.217395205710e-02_dp), &
       (-1.373310553506e-02_dp, 1.068309662181e-02_dp), &
       (-1.654884806347e-01_dp, 2.340650228669e-01_dp), &
       (1.548687131709e-01_dp, 1.011694249800e+00_dp), &
       (9.229883394282e-02_dp, 1.205630515721e-02_dp), &
       (-9.337777310901e-02_dp, -1.200294984142e-02_dp), &
       (-5.561200920781e-02_dp, 3.969775065242e-02_dp), &
       (-2.678446423955e-02_dp, 3.324748893749e-01_dp), &
       (-6.948768943392e-02_dp, -1.870468445852e-02_dp), &
       (-1.101024262247e-02_dp, -8.137115192710e-03_dp)], [4, 7, 3])
! Binding touching pairs of the held-out corpus (orders of the previous table: error
! 1e-3, 1e-5, 4e-5): vertex, sector angle 34 deg, q 0.17, kd 12, rotated source (angle
! row); vertex, q 0.17, kd 16; self, q 0.19, kd 12, rotated source.  Nodes bx (3, 6, 2,
! n) of T and T', k bk, source n x f where brot.  bsum: checksums sum_ab z (a, b) (a +
! 0.37 b) of L, nL, K, nK at order 44 (order 36 agrees to 2e-12).
  real(dp), parameter :: bx(3, 6, 2, 3) = reshape([ &
       0.0_dp, 0.0_dp, 0.025639436_dp, 0.24314364_dp, 0.76423013_dp, 0.49040838_dp, &
       -0.19197081_dp, 0.0_dp, 0.014354049_dp, 0.013814146_dp, 0.36143839_dp, &
       0.1481637_dp, -0.09548861_dp, 0.0_dp, 0.015660857_dp, 0.12709171_dp, &
       0.39946476_dp, 0.19254926_dp, 0.0_dp, 0.0_dp, 0.025639436_dp, -0.40412118_dp, &
       -0.78106232_dp, 0.20519754_dp, -0.72001348_dp, -0.43867097_dp, 0.18366076_dp, &
       -0.55404947_dp, -0.61855709_dp, 0.16933607_dp, -0.37222303_dp, -0.2267783_dp, &
       0.023227904_dp, -0.21234404_dp, -0.41040642_dp, 0.028619051_dp, 0.0_dp, &
       0.0_dp, -0.002508928_dp, -0.065169568_dp, 0.99069304_dp, 0.082306041_dp, &
       -0.17372513_dp, 0.0_dp, 0.00019034859_dp, -0.11854067_dp, 0.50362104_dp, &
       0.019201876_dp, -0.082429013_dp, 0.0_dp, -0.00041573952_dp, -0.032399193_dp, &
       0.49252521_dp, 0.011221989_dp, 0.0_dp, 0.0_dp, -0.002508928_dp, 0.35295452_dp, &
       -0.53069204_dp, 0.042953775_dp, 0.78999192_dp, -0.60759343_dp, 0.023281389_dp, &
       0.57581555_dp, -0.56990682_dp, 0.036843176_dp, 0.38496578_dp, -0.29608237_dp, &
       0.0016220797_dp, 0.17565261_dp, -0.2641061_dp, 0.0098982268_dp, &
       -0.46718065_dp, -0.053978044_dp, -0.030202394_dp, 0.51704207_dp, &
       -0.053978044_dp, -0.20713641_dp, -0.04986142_dp, 0.10795609_dp, &
       -0.0067382682_dp, 0.22254054_dp, 0.030145357_dp, -0.073477489_dp, &
       -0.27023962_dp, 0.02244181_dp, -0.0024401481_dp, 0.0034880728_dp, &
       -0.053978044_dp, -0.012808459_dp, -0.46718065_dp, -0.053978044_dp, &
       -0.030202394_dp, 0.51704207_dp, -0.053978044_dp, -0.20713641_dp, &
       -0.04986142_dp, 0.10795609_dp, -0.0067382682_dp, 0.22254054_dp, &
       0.030145357_dp, -0.073477489_dp, -0.27023962_dp, 0.02244181_dp, &
       -0.0024401481_dp, 0.0034880728_dp, -0.053978044_dp, -0.012808459_dp &
       ], [3, 6, 2, 3])
  complex(dp), parameter :: bk(3) = [ &
       (11.64651_dp, 2.8911609_dp), (16.0_dp, 0.0_dp), (11.784983_dp, 2.2614558_dp)]
  logical, parameter :: brot(3) = [.true., .false., .true.]
  complex(dp), parameter :: bsum(4, 3) = reshape([ &
       (2.112840295951e-03_dp, 4.877681721045e-04_dp), &
       (4.041198802137e-03_dp, 7.412915855278e-04_dp), &
       (-1.247767178204e-04_dp, -3.965123378302e-04_dp), &
       (-2.517954376246e-04_dp, 9.410004618106e-05_dp), &
       (1.925487168158e-03_dp, -2.544354349066e-03_dp), &
       (1.707182295719e-03_dp, -3.014200514351e-04_dp), &
       (-8.412039989021e-05_dp, -7.955647709695e-05_dp), &
       (-7.335370664222e-05_dp, 7.221935778543e-06_dp), &
       (-7.650631885586e-03_dp, 4.213201352335e-04_dp), &
       (3.321846964645e-01_dp, -3.393647305351e-01_dp), &
       (2.150653510086e-02_dp, 7.203582036520e-03_dp), &
       (-7.032897746553e-04_dp, 1.773386472005e-04_dp)], [4, 3])
! Flat touching triangles: fa, edge neighbour fb, vertex neighbour fc, fa permuted.
  real(dp), parameter :: fa(9) = [0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.1_dp, &
       0.3_dp, 0.9_dp, 0.05_dp]
  real(dp), parameter :: fb(9) = [1.0_dp, 0.0_dp, 0.1_dp, 1.2_dp, 0.9_dp, -0.2_dp, &
       0.3_dp, 0.9_dp, 0.05_dp]
  real(dp), parameter :: fc(9) = [0.0_dp, 0.0_dp, 0.0_dp, -0.7_dp, 0.6_dp, 0.2_dp, &
       -0.5_dp, -0.6_dp, 0.1_dp]
  real(dp), parameter :: fp(9) = [0.3_dp, 0.9_dp, 0.05_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
       1.0_dp, 0.0_dp, 0.1_dp]

  call run_checks(one)

contains

!=========================================================================================
! The check called name.

  subroutine one(name)
    implicit none

! Parameters
    character(len=*), intent(in) :: name

! Local variables
    integer :: p

    p = ichar(name(len(name):)) - ichar('0')
    select case (name)
    case ('flat_rwg')
      call flat_rwg()
    case ('flat_tables_1', 'flat_tables_2', 'flat_tables_3')
      call flat_tables(p)
    case ('prototype_1', 'prototype_2')
      call prototype(p)
    case ('flat_touch_1', 'flat_touch_2', 'flat_touch_3', 'flat_touch_4')
      call flat_touch(p)
    case ('prototype_touch_1', 'prototype_touch_2', 'prototype_touch_3')
      call prototype_touch(p)
    case ('skew_flat_1', 'skew_flat_2', 'skew_flat_3')
      call skew(p, .false., 15.0_dp, 33.0_dp)
    case ('skew_curved_1', 'skew_curved_2', 'skew_curved_3')
      call skew(p, .true., 15.0_dp, 33.0_dp)
    case ('thin_1', 'thin_2', 'thin_3')
      call skew(p, .true., 8.2_dp, 8.2_dp)
    case ('near_gap')
      call near_gap()
    case ('touch_kd16_1', 'touch_kd16_2', 'touch_kd16_3')
      call touch_kd16(p)
    case ('touch_paths_1', 'touch_paths_2', 'touch_paths_3')
      call touch_paths(p)
    case ('near_prototype')
      call near_prototype()
    case ('near_flat')
      call near_flat()
    case ('near_reciprocity')
      call near_reciprocity()
    case ('near_orders')
      call near_orders()
    case ('near_static_1', 'near_static_2', 'near_static_3')
      call near_static(p)
    case ('near_curvature')
      call near_curvature()
    case ('touch_orders')
      call touch_orders()
    case ('touch_bind')
      call touch_bind()
    case ('forced_order')
      call forced_order()
    case ('reciprocity')
      call reciprocity()
    case ('classes')
      call classes()
    case ('fast_preset')
      call fast_preset()
    case ('far_orders')
      call far_orders()
    case ('far_corpus_1', 'far_corpus_2', 'far_corpus_3', 'far_corpus_4')
      call far_corpus(p)
    case ('status')
      call status()
    case ('entry_status')
      call entry_status()
    case default
      call check(.false., 'unknown check '//name)
    end select

! Finished
    return
  end subroutine one


!=========================================================================================
! Nodes (3, 6) of the triangle v: vertices, then the mid node of the edge opposite vertex
! l, moved by b along the unit normal.

  pure function cnodes(v, b) result(x)
    implicit none

! Parameters
    real(dp), intent(in) :: v(9)
    real(dp), value :: b
    real(dp) :: x(3, 6)

! Local variables
    real(dp) :: n(3)
    integer :: l

    x(:, 1:3) = reshape(v, [3, 3])
    n = cross3(x(:, 2) - x(:, 1), x(:, 3) - x(:, 1))
    n = n/norm2(n)
    do l = 1, 3
      x(:, 3 + l) = (x(:, mod(l, 3) + 1) + x(:, mod(l + 1, 3) + 1))/2 + b*n
    end do

! Finished
    return
  end function cnodes


!=========================================================================================
! Status of the RWG blocks of the curved pair xt, xs through the C entry.

  integer function cblocks(xt, xs, kk, ops, order, z, r)
    implicit none

! Parameters
    real(dp), intent(in) :: xt(3, 6), xs(3, 6)
    complex(dp), value :: kk
    integer, value :: ops, order
    complex(c_double_complex), intent(inout), target :: z(3, 3, 4)
    real(c_double), intent(inout), target :: r(3, 3, 2)

    cblocks = peakmom_eval_tested_pair_curved(xt, xs, kk%re, kk%im, 1, 1, 1, 3, 3, &
         c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, ops, order, c_loc(z(1, 1, 1)), &
         c_loc(z(1, 1, 2)), c_loc(z(1, 1, 3)), c_loc(z(1, 1, 4)), c_loc(r(1, 1, 1)), &
         c_loc(r(1, 1, 2)))

! Finished
    return
  end function cblocks


!=========================================================================================
! Flat nodes: the four RWG blocks equal the planar entry within 1e-6 at the frozen orders
! and within 1e-11 at orders 14 (curved), 32 (planar); identity terms 0.

  subroutine flat_rwg()
    implicit none

! Local variables
    complex(dp) :: z(3, 3, 4), zp(3, 3, 4)
    real(dp) :: r(3, 3, 2), rp(3, 3, 2)
    integer :: st, sp, op, io

    do io = 1, 2
      r = 1
      sp = blocks(vt, vs, cmplx(k, 0.0_dp, dp), 1, 1, 15, pord(io), zp, rp)
      st = cblocks(cnodes(vt, 0.0_dp), cnodes(vs, 0.0_dp), cmplx(k, 0.0_dp, dp), 15, &
           cord(io), z, r)
      call check(st.eq.0 .and. sp.eq.0, 'flat RWG pair: status')
      do op = 1, 4
        call check(rel([z(:, :, op)], [zp(:, :, op)]).lt.bound(io), &
             'flat RWG pair equals the planar entry: '//'L nLK nK'(2*op - 1:2*op))
      end do
      call check(all(abs(r).le.0.0_dp), 'far pair: identity terms are zero')
    end do

! Finished
    return
  end subroutine flat_rwg


!=========================================================================================
! Flat nodes, caller tables of order p with nbf = 4: reference tables fh, dh against the
! planar tables fk = J fh / 2A, df = dh / 2A; bounds as flat_rwg.

  subroutine flat_tables(p)
    implicit none

! Parameters
    integer, value :: p

! Local variables
    integer, parameter :: nb = 4
    real(dp), target :: fh(2, (p + 1)*(p + 2)/2, nb, 2), dh((p + 1)*(p + 2)/2, nb, 2)
    real(dp), target :: fk(3, (p + 1)*(p + 2)/2, nb, 2), df((p + 1)*(p + 2)/2, nb, 2)
    real(dp), target :: dn((p + 1)*(p + 2)/2, nb, 2), r(nb, nb, 2), rp(nb, nb, 2)
    complex(dp), target :: z(nb, nb, 4), zp(nb, nb, 4)
    real(dp) :: v(3, 3, 2), a2
    integer :: m, s, a, j, st, sp, op, io

    m = (p + 1)*(p + 2)/2
    v(:, :, 1) = reshape(vt, [3, 3])
    v(:, :, 2) = reshape(vs, [3, 3])
    dn = 0
    do s = 1, 2
      a2 = norm2(cross3(v(:, 2, s) - v(:, 1, s), v(:, 3, s) - v(:, 1, s)))
      do a = 1, nb
        do j = 1, m
          fh(:, j, a, s) = [sin(1.3_dp*j + 0.7_dp*a + s), cos(0.9_dp*j - 1.1_dp*a + s)]
          dh(j, a, s) = sin(0.4_dp*j*a + s)
          fk(:, j, a, s) = (fh(1, j, a, s)*(v(:, 2, s) - v(:, 1, s)) + &
               fh(2, j, a, s)*(v(:, 3, s) - v(:, 1, s)))/a2
          df(j, a, s) = dh(j, a, s)/a2
        end do
      end do
    end do
    do io = 1, 2
      sp = peakmom_eval_tested_pair(vt, vs, k, 0.0_dp, 0, 0, p, nb, nb, &
           c_loc(fk(1, 1, 1, 1)), c_loc(df(1, 1, 1)), c_loc(dn(1, 1, 1)), &
           c_loc(fk(1, 1, 1, 2)), c_loc(df(1, 1, 2)), c_loc(dn(1, 1, 2)), 15, pord(io), &
           c_loc(zp(1, 1, 1)), c_loc(zp(1, 1, 2)), c_loc(zp(1, 1, 3)), &
           c_loc(zp(1, 1, 4)), c_loc(rp(1, 1, 1)), c_loc(rp(1, 1, 2)))
      st = peakmom_eval_tested_pair_curved(cnodes(vt, 0.0_dp), cnodes(vs, 0.0_dp), k, &
           0.0_dp, 0, 0, p, nb, nb, c_loc(fh(1, 1, 1, 1)), c_loc(dh(1, 1, 1)), &
           c_loc(fh(1, 1, 1, 2)), c_loc(dh(1, 1, 2)), 15, cord(io), c_loc(z(1, 1, 1)), &
           c_loc(z(1, 1, 2)), c_loc(z(1, 1, 3)), c_loc(z(1, 1, 4)), c_loc(r(1, 1, 1)), &
           c_loc(r(1, 1, 2)))
      call check(st.eq.0 .and. sp.eq.0, 'flat table pair: status')
      do op = 1, 4
        call check(rel([z(:, :, op)], [zp(:, :, op)]).lt.bound(io), &
             'flat table pair equals the planar entry: '//'L nLK nK'(2*op - 1:2*op))
      end do
    end do

! Finished
    return
  end subroutine flat_tables


!=========================================================================================
! Curved far pair at the frozen orders against the prototype within 1e-7: ik = 1 real k,
! 2 complex k.

  subroutine prototype(ik)
    implicit none

! Parameters
    integer, value :: ik

! Local variables
    complex(dp) :: z(3, 3, 4)
    real(dp) :: r(3, 3, 2)
    integer :: st, op

    st = cblocks(cnodes(vt, bulge(1)), cnodes(vs, bulge(2)), &
         merge(cmplx(k, 0.0_dp, dp), kc, ik.eq.1), 15, 0, z, r)
    call check(st.eq.0, 'curved pair: status')
    do op = 1, 4
      call check(rel([z(:, :, op)], [ref(:, :, op, ik)]).lt.1.0e-7_dp, &
           'curved pair equals the prototype: '//'L nLK nK'(2*op - 1:2*op))
    end do

! Finished
    return
  end subroutine prototype


!=========================================================================================
! Flat touching pair ic = 1 self, 2 edge, 3 vertex, 4 self with permuted source vertices:
! RWG blocks and identity terms equal the planar entry within 1e-8 of the largest L
! entry; reciprocity of L.

  subroutine flat_touch(ic)
    implicit none

! Parameters
    integer, value :: ic

! Local variables
    complex(dp) :: z(3, 3, 4), zp(3, 3, 4), zr(3, 3, 4)
    real(dp) :: r(3, 3, 2), rp(3, 3, 2), v(9), big
    integer :: st, op

    v = fa
    if (ic.eq.2) v = fb
    if (ic.eq.3) v = fc
    if (ic.eq.4) v = fp
    st = blocks(fa, v, kc, 1, 1, 15, 0, zp, rp)
    st = st + cblocks(cnodes(fa, 0.0_dp), cnodes(v, 0.0_dp), kc, 15, 0, z, r)
    call check(st.eq.0, 'flat touching pair: status')
    big = maxval(abs(zp(:, :, 1)))
    do op = 1, 4
      call check(maxval(abs(z(:, :, op) - zp(:, :, op))).lt.1.0e-8_dp*big, &
           'flat touching pair equals the planar entry: '//'L nLK nK'(2*op - 1:2*op))
    end do
    call check(maxval(abs(r - rp)).lt.1.0e-12_dp, 'identity terms equal the planar entry')
    st = cblocks(cnodes(v, 0.0_dp), cnodes(fa, 0.0_dp), kc, 1, 0, zr, r)
    call check(st.eq.0 .and. rel([z(:, :, 1)], [transpose(zr(:, :, 1))]).lt.1.0e-9_dp, &
         'flat touching pair: L is symmetric')

! Finished
    return
  end subroutine flat_touch


!=========================================================================================
! Curved touching pair (1, is): is = 1 self, 2 edge, 3 vertex, at the frozen orders
! against the prototype at higher orders within 1e-7; the self pair has identity terms,
! the
! others zero; K of the curved self pair is not zero.

  subroutine prototype_touch(is)
    implicit none

! Parameters
    integer, value :: is

! Local variables
    complex(dp) :: z(3, 3, 4)
    real(dp) :: r(3, 3, 2)
    integer :: st, op

    st = cblocks(xc(:, :, 1), xc(:, :, is), kc, 15, 0, z, r)
    call check(st.eq.0, 'curved touching pair: status')
    do op = 1, 4
      call check(rel([z(:, :, op)], [reft(:, :, op, is)]).lt.1.0e-7_dp, &
           'curved touching pair equals the prototype: '//'L nLK nK'(2*op - 1:2*op))
    end do
    if (is.eq.1) then
      call check(maxval(abs(z(:, :, 3))).gt.1.0e-3_dp*maxval(abs(z(:, :, 1))), &
           'curved self pair: K is not zero')
      call check(maxval(abs(r(:, :, 2) - transpose(r(:, :, 2)))).lt.1.0e-13_dp .and. &
           minval([(r(op, op, 2), op = 1, 3)]).gt.0.0_dp .and. &
           maxval(abs(r(:, :, 1) + transpose(r(:, :, 1)))).lt.1.0e-13_dp, &
           'self pair: i4nK is a Gram matrix, i4K is antisymmetric')
    else
      call check(all(abs(r).le.0.0_dp), 'edge, vertex pair: identity terms are zero')
    end if

! Finished
    return
  end subroutine prototype_touch


!=========================================================================================
! Triangle with base angles al, be (degrees) against itself (ic = 1), its mirror image
! folded to a wedge of 20 deg about the longest edge (2), its image through the vertex
! of the widest angle, turned by 40 deg (3).  Mid nodes moved by b along the normals.

  subroutine skew_pair(ic, b, al, be, vp, xt, xs)
    implicit none

! Parameters
    integer, value :: ic
    real(dp), value :: b, al, be
    real(dp), intent(out) :: vp(9, 2), xt(3, 6), xs(3, 6)

! Local variables
    real(dp), parameter :: deg = acos(-1.0_dp)/180
    real(dp) :: ta, tb, h, c(3), a(3), bb(3), cw, sw, d1(3), d2(3)

    ta = tan(al*deg)
    tb = tan(be*deg)
    h = ta*tb/(ta + tb)
    a = [0.0_dp, 0.0_dp, 0.0_dp]
    bb = [1.0_dp, 0.0_dp, 0.0_dp]
    c = [h/ta, h, 0.0_dp]
    vp(:, 1) = [a, bb, c]
    if (ic.eq.1) then
      vp(:, 2) = vp(:, 1)
    else if (ic.eq.2) then
      cw = cos(20*deg)
      sw = sin(20*deg)
      vp(:, 2) = [bb, a, c(1), h*cw, h*sw]
    else
      cw = cos(40*deg)
      sw = sin(40*deg)
      vp(:, 1) = [c, a, bb]
      d1 = a - c
      d2 = bb - c
      vp(:, 2) = [c, c - [d1(1), cw*d1(2) - sw*d1(3), sw*d1(2) + cw*d1(3)], &
           c - [d2(1), cw*d2(2) - sw*d2(3), sw*d2(2) + cw*d2(3)]]
    end if
    xt = cnodes(vp(:, 1), b)
    xs = cnodes(vp(:, 2), merge(-b, b, ic.eq.2))
    if (ic.eq.2) xs(:, 6) = xt(:, 6)

! Finished
    return
  end subroutine skew_pair


!=========================================================================================
! Pair ic of triangles with base angles al, be (degrees) at the frozen orders, four
! blocks within 1e-6 of the largest L entry:
! flat nodes against the planar entry at order 32; curved nodes against order 26.

  subroutine skew(ic, curved, al, be)
    implicit none

! Parameters
    integer, value :: ic
    logical, value :: curved
    real(dp), value :: al, be

! Local variables
    complex(dp) :: z(3, 3, 4), zr(3, 3, 4)
    real(dp) :: r(3, 3, 2), rr(3, 3, 2), vp(9, 2), xt(3, 6), xs(3, 6)
    integer :: st, sr, op

    call skew_pair(ic, merge(al/1250, 0.0_dp, curved), al, be, vp, xt, xs)
    st = cblocks(xt, xs, kc, 15, 0, z, r)
    if (curved) then
      sr = cblocks(xt, xs, kc, 15, 26, zr, rr)
    else
      sr = blocks(vp(:, 1), vp(:, 2), kc, 1, 1, 15, 32, zr, rr)
    end if
    call check(st.eq.0 .and. sr.eq.0, 'skew pair: status')
    do op = 1, 4
      call check(maxval(abs(z(:, :, op) - zr(:, :, op))).lt. &
           1.0e-6_dp*max(maxval(abs(zr(:, :, 1))), maxval(abs(zr(:, :, op)))), &
           'skew pair, frozen orders: '//'L nLK nK'(2*op - 1:2*op))
    end do

! Finished
    return
  end subroutine skew


!=========================================================================================
! Stacked sheets z = 0.15 (x^2 + y^2) and the same + 0.005 (gap 0.005 diameter): frozen
! orders against order 32 within 1e-6.

  subroutine near_gap()
    implicit none

! Local variables
    complex(dp) :: z(3, 3, 4), zr(3, 3, 4)
    real(dp) :: r(3, 3, 2), rr(3, 3, 2), xt(3, 6), xs(3, 6)
    integer :: st, sr, op

    xt = cnodes([0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.5_dp, 0.866_dp, &
         0.0_dp], 0.0_dp)
    xs = xt
    xs(1, :) = xs(1, :) + 0.3_dp
    xs(2, :) = xs(2, :) + 0.2_dp
    xt(3, :) = 0.15_dp*(xt(1, :)**2 + xt(2, :)**2)
    xs(3, :) = 0.15_dp*(xs(1, :)**2 + xs(2, :)**2) + 0.005_dp
    st = cblocks(xt, xs, (4.0_dp, 0.0_dp), 15, 0, z, r)
    sr = cblocks(xt, xs, (4.0_dp, 0.0_dp), 15, 32, zr, rr)
    call check(st.eq.0 .and. sr.eq.0, 'stacked sheets: status')
    do op = 1, 4
      call check(maxval(abs(z(:, :, op) - zr(:, :, op))).lt. &
           1.0e-6_dp*max(maxval(abs(zr(:, :, 1))), maxval(abs(zr(:, :, op)))), &
           'stacked sheets, gap 0.005: '//'L nLK nK'(2*op - 1:2*op))
    end do

! Finished
    return
  end subroutine near_gap


!=========================================================================================
! Curved touching pair (1, is) at |k| diameter 16: frozen orders against order 26 within
! 1e-6.

  subroutine touch_kd16(is)
    implicit none

! Parameters
    integer, value :: is

! Local variables
    complex(dp) :: z(3, 3, 4), zr(3, 3, 4), kk
    real(dp) :: r(3, 3, 2), rr(3, 3, 2), dm
    integer :: st, sr, op, i, j

    dm = 0
    do i = 1, 3
      do j = 1, 3
        dm = max(dm, norm2(xc(:, i, 1) - xc(:, j, 1)), norm2(xc(:, i, is) - xc(:, j, is)))
      end do
    end do
    kk = cmplx(16/dm, 0.0_dp, dp)
    st = cblocks(xc(:, :, 1), xc(:, :, is), kk, 15, 0, z, r)
    sr = cblocks(xc(:, :, 1), xc(:, :, is), kk, 15, 26, zr, rr)
    call check(st.eq.0 .and. sr.eq.0, 'touching pair, kd 16: status')
    do op = 1, 4
      call check(maxval(abs(z(:, :, op) - zr(:, :, op))).lt. &
           1.0e-6_dp*max(maxval(abs(zr(:, :, 1))), maxval(abs(zr(:, :, op)))), &
           'touching pair, kd 16, frozen orders: '//'L nLK nK'(2*op - 1:2*op))
    end do

! Finished
    return
  end subroutine touch_kd16


!=========================================================================================
! Touching routes of degree p at order 9, tables as flat_tables on both sides: runs of
! tpath.  Four block checksums equal tpath within 1e-12; each operator alone equals its
! block of ops 15 within 1e-13.

  subroutine touch_paths(p)
    implicit none

! Parameters
    integer, value :: p

! Local variables
    integer, parameter :: nb = 4
    integer, parameter :: run_c(7) = [1, 2, 3, 4, 1, 3, 4]
    integer, parameter :: run_r(7) = [0, 0, 0, 0, 1, 1, 1]
    type(pm_cfamily) :: ft, fs
    real(dp) :: fh(2, (p + 1)*(p + 2)/2, nb), dh((p + 1)*(p + 2)/2, nb), xs(3, 6)
    real(dp) :: r(nb, nb, 2), w(nb, nb)
    complex(dp) :: z(nb, nb, 4), zo(nb, nb, 4)
    integer :: a, j, ir, st, so, op

    do a = 1, nb
      do j = 1, (p + 1)*(p + 2)/2
        fh(:, j, a) = [sin(1.3_dp*j + 0.7_dp*a + 1), cos(0.9_dp*j - 1.1_dp*a + 1)]
        dh(j, a) = sin(0.4_dp*j*a + 1)
      end do
      w(a, :) = [(a + 0.37_dp*j, j = 1, nb)]
    end do
    do ir = 1, 7
      xs = xc(:, :, max(1, run_c(ir) - 1))
      if (run_c(ir).eq.2) xs = xc(:, [2, 3, 1, 5, 6, 4], 1)
      call pm_cfamily_set(xc(:, :, 1), p, nb, .false., fh, dh, ft, st)
      call pm_cfamily_set(xs, p, nb, .false., fh, dh, fs, so)
      if (run_r(ir).eq.1) call pm_cfamily_rotate(fs)
      call check(st.eq.0 .and. so.eq.0, 'touching routes: families')
      call pm_ctested_pair(ft, fs, kc, 15, 9, z(:, :, 1), z(:, :, 2), z(:, :, 3), &
           z(:, :, 4), r(:, :, 1), r(:, :, 2), st)
      call check(st.eq.0, 'touching routes: status')
      do op = 1, 4
        call check(abs(sum(z(:, :, op)*w) - tpath(op, ir, p)).lt. &
             1.0e-12_dp*sum(abs(z(:, :, op))*w), &
             'touching routes equal the literals: '//'L nLK nK'(2*op - 1:2*op))
        call pm_ctested_pair(ft, fs, kc, 2**(op - 1), 9, zo(:, :, 1), zo(:, :, 2), &
             zo(:, :, 3), zo(:, :, 4), r(:, :, 1), r(:, :, 2), st)
        call check(st.eq.0 .and. maxval(abs(zo(:, :, op) - z(:, :, op))).le. &
             1.0e-13_dp*maxval(abs(z(:, :, op))), &
             'touching routes, one operator equals ops 15: '//'L nLK nK'(2*op - 1:2*op))
      end do
    end do

! Finished
    return
  end subroutine touch_paths


!=========================================================================================
! Frozen touching orders (tab:cv-ftouch) at kd band edges, shape bands (q, edge wedge,
! vertex sector angle), p, thin and rotated rules; fast preset rows (tab:cv-fast).  The
! out-of-plane vertex pair: sector angle 23 deg, edge-edge angle 49 deg.

  subroutine touch_orders()
    implicit none

! Local variables
    real(dp), parameter :: o(3) = 0, ex(3) = [1.0_dp, 0.0_dp, 0.0_dp]
    real(dp), parameter :: h = sqrt(3.0_dp)/2
    real(dp), parameter :: ce(3) = [0.5_dp, h, 0.0_dp]
    real(dp), parameter :: s1(3) = [0.65089522_dp, 0.65089522_dp, 0.39073113_dp]
    real(dp), parameter :: s2(3) = [-0.2_dp, -0.2_dp, 0.96_dp]/0.99979998_dp
    type(pm_cfamily) :: ft, fs
    real(dp) :: e3(1, 1, 1), e2(1, 1), w
    integer :: n(4), st, i
    real(dp), parameter :: wd(3) = [180.0_dp, 60.0_dp, 20.0_dp]
    character(*), parameter :: wn(3) = ['wedge 180', 'wedge 60 ', 'wedge 20 ']
! Edge rows: bands 1 to 3 at kd 1; band 3 at kd 12.01, p 2; fast band 1; band 1 at kd
! 2.01, 8 and 12.01.
    integer, parameter :: eband(4, 8) = reshape([8, 8, 8, 8, 8, 8, 20, 15, 12, 12, 20, &
         17, 17, 15, 21, 18, 5, 5, 5, 5, 8, 8, 8, 9, 12, 12, 12, 12, 16, 16, 12, 15], &
         [4, 8])
    real(dp), parameter :: ekd(3) = [2.01_dp, 8.0_dp, 12.01_dp]

    call tri_family(o, ex, ce, ft)
    call pm_ctouch_order(ft, ft, pm_ckind_self, 2.0_dp, n)
    call check(all(n.eq.[8, 7, 6, 10]), 'self, kd 2')
    call pm_ctouch_order(ft, ft, pm_ckind_self, 2.01_dp, n)
    call check(all(n.eq.[8, 7, 7, 10]), 'self, kd 2.01')
    ft%p = 3
    call pm_ctouch_order(ft, ft, pm_ckind_self, 13.0_dp, n)
    call check(all(n.eq.[19, 15, 15, 15]), 'self, kd 13, p 3: n1 plus 3 (p - 1)')
    call tri_family(o, ex, [0.5_dp, 0.4_dp, 0.0_dp], ft)
    call pm_ctouch_order(ft, ft, pm_ckind_self, 1.0_dp, n)
    call check(all(n.eq.[8, 7, 6, 14]), 'self, q 0.4')
    call tri_family(o, ex, [0.5_dp, 0.2_dp, 0.0_dp], ft)
    call pm_ctouch_order(ft, ft, pm_ckind_self, 1.0_dp, n)
    call check(all(n.eq.[9, 8, 7, 21]), 'self, q 0.2')
    call tri_family(o, ex, [0.5_dp, 0.1_dp, 0.0_dp], ft)
    call pm_ctouch_order(ft, ft, pm_ckind_self, 1.0_dp, n)
    call check(all(n.eq.[9, 8, 7, 27]), 'self, thin')
    call check(all(pm_cfast_touch(ft, ft, pm_ckind_self).eq.[6, 5, 4, 17]), &
         'fast, self, thin')
    call tri_family(o, ex, ce, ft)
    call tri_family(o, [-0.5_dp, h, 0.0_dp], -ex, fs)
    call pm_ctouch_order(ft, fs, pm_ckind_vertex, 4.0_dp, n)
    call check(all(n.eq.[9, 7, 9, 7]), 'vertex, sector angle 60')
    call pm_ctouch_order(ft, fs, pm_ckind_vertex, 13.0_dp, n)
    call check(all(n.eq.[19, 12, 13, 12]), 'vertex, sector angle 60, kd 13')
    call check(all(pm_cfast_touch(ft, fs, pm_ckind_vertex).eq.[5, 4, 5, 4]), &
         'fast, vertex')
    call tri_family(o, ex, [0.0_dp, 1.0_dp, 0.0_dp], ft)
    call tri_family(o, s1, s2, fs)
    call pm_ctouch_order(ft, fs, pm_ckind_vertex, 4.0_dp, n)
    call check(all(n.eq.[10, 12, 22, 11]), 'vertex, sector angle 23: angle row')
    call pm_ctouch_order(ft, fs, pm_ckind_vertex, 13.0_dp, n)
    call check(all(n.eq.[20, 20, 24, 20]), 'vertex, sector angle 23, kd 13: angle row')
    call check(all(pm_cfast_touch(ft, fs, pm_ckind_vertex).eq.[5, 10, 14, 9]), &
         'fast, vertex, sector angle 23')
    call tri_family(o, ex, [0.5_dp, 0.1_dp, 0.0_dp], ft)
    call tri_family(o, [-0.5_dp, -0.1_dp, 0.0_dp], -ex, fs)
    call pm_ctouch_order(ft, fs, pm_ckind_vertex, 1.0_dp, n)
    call check(all(n.eq.[8, 22, 22, 17]), 'vertex, thin')
    call tri_family(o, ex, ce, ft)
    do i = 1, 3
      w = wd(i)*acos(-1.0_dp)/180
      call tri_family(ex, o, [0.5_dp, h*cos(w), h*sin(w)], fs)
      call pm_ctouch_order(ft, fs, pm_ckind_edge, 1.0_dp, n)
      call check(all(n.eq.eband(:, i)), 'edge, '//trim(wn(i)))
    end do
    call tri_family(ex, o, [0.5_dp, -h, 0.0_dp], fs)
    do i = 1, 3
      call pm_ctouch_order(ft, fs, pm_ckind_edge, ekd(i), n)
      call check(all(n.eq.eband(:, 5 + i)), 'edge, wedge 180, kd band edges')
    end do
    w = wd(3)*acos(-1.0_dp)/180
    call tri_family(ex, o, [0.5_dp, h*cos(w), h*sin(w)], fs)
    ft%p = 2
    call pm_ctouch_order(ft, fs, pm_ckind_edge, 12.01_dp, n)
    call check(all(n.eq.eband(:, 4)), 'edge, wedge 20, kd 12.01, p 2')
    e3 = 0
    e2 = 0
    call pm_cfamily_set(cnodes([ex, o, [0.5_dp, -h, 0.0_dp]], 0.3_dp), 1, 3, .true., e3, &
         e2, fs, st)
    call tri_family(o, ex, ce, ft)
    call pm_ctouch_order(ft, fs, pm_ckind_edge, 1.0_dp, n)
    call check(st.eq.0 .and. all(n.eq.eband(:, 1)), 'edge, curved source')
    call pm_cfamily_rotate(fs)
    call pm_ctouch_order(ft, fs, pm_ckind_edge, 1.0_dp, n)
    call check(all(n.eq.eband(:, 1) + 6), 'edge, curved rotated source: plus 6')
    call check(all(pm_cfast_touch(ft, fs, pm_ckind_edge).eq.eband(:, 5)), 'fast, edge')

! Finished
    return
  end subroutine touch_orders


!=========================================================================================
! Binding touching pairs (bx): frozen orders against the literals of order 44 within 1e-7
! of sum_ab |z (a, b)| (a + 0.37 b) per block (previous orders: 2e-7 to 6e-5).

  subroutine touch_bind()
    implicit none

! Local variables
    complex(c_double_complex), target :: z(3, 3, 4)
    real(c_double), target :: r(3, 3, 2)
    real(dp) :: w(3, 3), sc
    integer :: st, i, a, b, op

    do b = 1, 3
      do a = 1, 3
        w(a, b) = a + 0.37_dp*b
      end do
    end do
    do i = 1, size(bk)
      st = peakmom_eval_tested_pair_curved(bx(:, :, 1, i), bx(:, :, 2, i), bk(i)%re, &
           bk(i)%im, 1, merge(2, 1, brot(i)), 1, 3, 3, c_null_ptr, c_null_ptr, &
           c_null_ptr, c_null_ptr, 15, 0, c_loc(z(1, 1, 1)), c_loc(z(1, 1, 2)), &
           c_loc(z(1, 1, 3)), c_loc(z(1, 1, 4)), c_loc(r(1, 1, 1)), c_loc(r(1, 1, 2)))
      call check(st.eq.0, 'binding pair: status')
      do op = 1, 4
        sc = sum(abs(z(:, :, op))*w)
        call check(abs(sum(z(:, :, op)*w) - bsum(op, i)).lt.1.0e-7_dp*sc, &
             'binding pair, frozen orders: '//'L nLK nK'(2*op - 1:2*op))
      end do
    end do

! Finished
    return
  end subroutine touch_bind


!=========================================================================================
! Nodes of the curved near pair.

  subroutine near_pair(xt, xs)
    implicit none

! Parameters
    real(dp), intent(out) :: xt(3, 6), xs(3, 6)

    xt = cnodes(vt, near_bulge(1))
    xs = cnodes(vt + [near_shift, near_shift, near_shift], near_bulge(2))

! Finished
    return
  end subroutine near_pair


!=========================================================================================
! Curved near pair at the frozen orders: the four blocks equal the prototype at the same
! orders within 1e-9; identity terms 0.

  subroutine near_prototype()
    implicit none

! Local variables
    complex(dp) :: z(3, 3, 4)
    real(dp) :: r(3, 3, 2), xt(3, 6), xs(3, 6)
    integer :: st, op

    call near_pair(xt, xs)
    st = cblocks(xt, xs, kc, 15, 0, z, r)
    call check(st.eq.0, 'curved near pair: status')
    do op = 1, 4
      call check(rel([z(:, :, op)], [refn(:, :, op)]).lt.1.0e-9_dp, &
           'curved near pair equals the prototype: '//'L nLK nK'(2*op - 1:2*op))
    end do
    call check(all(abs(r).le.0.0_dp), 'near pair: identity terms are zero')

! Finished
    return
  end subroutine near_prototype


!=========================================================================================
! Flat near pair: the four RWG blocks equal the planar entry within 1e-6 of the largest L
! entry at the frozen orders and within 1e-9 at order 16 (curved), 32 (planar).

  subroutine near_flat()
    implicit none

! Local variables
    complex(dp) :: z(3, 3, 4), zp(3, 3, 4)
    real(dp) :: r(3, 3, 2), rp(3, 3, 2), vn(9), big
    integer :: st, op, io

    vn = vt + [near_shift, near_shift, near_shift]
    do io = 1, 2
      st = blocks(vt, vn, kc, 1, 1, 15, merge(0, 32, io.eq.1), zp, rp)
      st = st + cblocks(cnodes(vt, 0.0_dp), cnodes(vn, 0.0_dp), kc, 15, &
           merge(0, 16, io.eq.1), z, r)
      call check(st.eq.0, 'flat near pair: status')
      big = maxval(abs(zp(:, :, 1)))
      do op = 1, 4
        call check(maxval(abs(z(:, :, op) - zp(:, :, op))).lt. &
             merge(1.0e-6_dp, 1.0e-9_dp, io.eq.1)*big, &
             'flat near pair equals the planar entry: '//'L nLK nK'(2*op - 1:2*op))
      end do
    end do

! Finished
    return
  end subroutine near_flat


!=========================================================================================
! Curved near pair: L and K of (T, S) equal the transposes of L and K of (S, T) within
! 1e-6 (outer rule and extraction change sides).

  subroutine near_reciprocity()
    implicit none

! Local variables
    complex(dp) :: z(3, 3, 4), zr(3, 3, 4)
    real(dp) :: r(3, 3, 2), xt(3, 6), xs(3, 6)
    integer :: st

    call near_pair(xt, xs)
    st = cblocks(xt, xs, kc, 5, 0, z, r) + cblocks(xs, xt, kc, 5, 0, zr, r)
    call check(st.eq.0, 'near reciprocity: status')
    call check(rel([z(:, :, 1)], [transpose(zr(:, :, 1))]).lt.1.0e-6_dp, &
         'near pair: L is symmetric')
    call check(rel([z(:, :, 3)], [transpose(zr(:, :, 3))]).lt.1.0e-6_dp, &
         'near pair: K is symmetric')

! Finished
    return
  end subroutine near_reciprocity


!=========================================================================================
! Frozen near orders; frozen against order 16 within 1e-6; order -1 within 1e-3; L
! alone (no gradient kernel) equals L of the full call.

  subroutine near_orders()
    implicit none

! Local variables
    type(pm_cfamily) :: ft, fs
    complex(dp) :: z(3, 3, 4), zf(3, 3, 4)
    real(dp) :: r(3, 3, 2), xt(3, 6), xs(3, 6), e3(1, 1, 1), e2(1, 1)
    integer :: st, n, nrem

    ! Sagitta / chord 0.070 (T), 0.053 (T'): below 0.08.
    call near_pair(xt, xs)
    call pm_cfamily_set(xt, 1, 3, .true., e3, e2, ft, st)
    call pm_cfamily_set(xs, 1, 3, .true., e3, e2, fs, st)
    call pm_cnear_order(ft, fs, 4.0_dp, n, nrem)
    call check(n.eq.10 .and. nrem.eq.8, 'near, p 1, kd 4: outer 10, remainder 8')
    call pm_cnear_order(ft, fs, 4.1_dp, n, nrem)
    call check(n.eq.10 .and. nrem.eq.10, 'near, p 1, kd 4.1: outer 10, remainder 10')
    st = cblocks(xt, xs, kc, 15, 0, z, r)
    st = st + cblocks(xt, xs, kc, 15, 16, zf, r)
    call check(st.eq.0 .and. rel([z], [zf]).lt.1.0e-6_dp, &
         'near: frozen order against order 16')
    st = cblocks(xt, xs, kc, 15, -1, zf, r)
    call check(st.eq.0 .and. rel([zf], [z]).lt.1.0e-3_dp, 'near: order -1 within 1e-3')
    st = cblocks(xt, xs, kc, 1, 0, zf, r)
    call check(st.eq.0 .and. rel([zf(:, :, 1)], [z(:, :, 1)]).lt.1.0e-12_dp, &
         'near: L alone equals L of the full call')

! Finished
    return
  end subroutine near_orders


!=========================================================================================
! Static moments M^d_ab, d = -9 to 1, against a composite Gauss rule within 1e-9 of the
! largest moment of each d.  ic = 1: point in the plane (w = 0) on the line of an edge
! (edge series); 2: point above the triangle; 3: point off the triangle, w = 1e-7.

  subroutine near_static(ic)
    implicit none

! Parameters
    integer, value :: ic

! Local variables
    integer, parameter :: np = 8, ng = 16
    integer, parameter :: lo(0:pm_cnear_nd) = [19, 9, 6, 3, 0, 0, 0, 19, 19, 19, 19, &
         19, 19]
    integer, parameter :: hi(0:pm_cnear_nd) = [-1, 11, 9, 7, 5, 3, 1, -1, -1, -1, -1, &
         -1, -1]
    real(dp), parameter :: tri(2, 3) = reshape([0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.2_dp, &
         0.9_dp], [2, 3])
    real(dp), parameter :: org(2, 3) = reshape([1.4_dp, 0.0_dp, 0.4_dp, 0.3_dp, -0.3_dp, &
         0.2_dp], [2, 3])
    real(dp), parameter :: hw(3) = [0.0_dp, 0.3_dp, 1.0e-7_dp]
    real(dp) :: md(0:pm_cnear_gmax, 0:pm_cnear_gmax, 0:pm_cnear_nd)
    real(dp) :: mq(0:pm_cnear_gmax, 0:pm_cnear_gmax, 0:pm_cnear_nd)
    real(dp) :: g(ng), gw(ng), pv(2, 3), u, v, s(2), wq, rr, err, big
    integer :: iu, iv, i, j, id, a, b, st

    do i = 1, 3
      pv(:, i) = tri(:, i) - org(:, ic)
    end do
    call pm_cnear_static(pv, hw(ic), lo, hi, md)
    call pm_gauss_1d(ng, g, gw, st)
    mq = 0
    do iu = 1, np
      do iv = 1, np
        do i = 1, ng
          do j = 1, ng
            u = (iu - 1 + g(i))/np
            v = (iv - 1 + g(j))/np
            s = pv(:, 1) + u*(1 - v)*(pv(:, 2) - pv(:, 1)) + u*v*(pv(:, 3) - pv(:, 1))
            wq = 0.9_dp*u*gw(i)*gw(j)/np**2
            rr = sqrt(hw(ic)**2 + s(1)**2 + s(2)**2)
            do id = 1, 6
              do a = 0, hi(id)
                do b = max(lo(id) - a, 0), hi(id) - a
                  mq(a, b, id) = mq(a, b, id) + wq*s(1)**a*s(2)**b*rr**(2*id - 11)
                end do
              end do
            end do
          end do
        end do
      end do
    end do
    do id = 1, 6
      err = 0
      big = 0
      do a = 0, hi(id)
        do b = max(lo(id) - a, 0), hi(id) - a
          err = max(err, abs(md(a, b, id) - mq(a, b, id)))
          big = max(big, abs(mq(a, b, id)))
        end do
      end do
      call check(err.lt.1.0e-9_dp*big, 'static moments against a composite rule: d = '// &
           '-9-7-5-3-1 1'(2*id - 1:2*id))
    end do

! Finished
    return
  end subroutine near_static


!=========================================================================================
! Near pair with test points beyond the centre of curvature of the source triangle: the
! metric with the curvature term is not positive definite; status 2.

  subroutine near_curvature()
    implicit none

! Local variables
    real(dp), parameter :: vn(9) = [0.3_dp, 0.3_dp, -0.1_dp, 0.5_dp, 0.3_dp, 1.6_dp, &
         0.3_dp, 0.5_dp, 1.6_dp]
    complex(dp) :: z(3, 3, 4)
    real(dp) :: r(3, 3, 2)
    integer :: st

    st = cblocks(cnodes(vn, 0.0_dp), cnodes(unit, -0.3_dp), kc, 1, 0, z, r)
    call check(st.eq.2, 'near pair beyond the centre of curvature: status 2')

! Finished
    return
  end subroutine near_curvature


!=========================================================================================
! Frozen order against order 16 within 1e-7; order -1 within 1e-3; one operator alone
! equals the same operator of the full call.

  subroutine forced_order()
    implicit none

! Local variables
    complex(dp) :: z(3, 3, 4), zf(3, 3, 4), z1(3, 3, 4)
    real(dp) :: r(3, 3, 2), xt(3, 6), xs(3, 6)
    integer :: st, op

    xt = cnodes(vt, bulge(1))
    xs = cnodes(vs, bulge(2))
    st = cblocks(xt, xs, kc, 15, 0, z, r)
    st = st + cblocks(xt, xs, kc, 15, 16, zf, r)
    call check(st.eq.0 .and. rel([z], [zf]).lt.1.0e-7_dp, 'frozen order against order 16')
    st = cblocks(xt, xs, kc, 15, -1, zf, r)
    call check(st.eq.0 .and. rel([zf], [z]).lt.1.0e-3_dp, 'order -1 within 1e-3')
    do op = 1, 4
      st = cblocks(xt, xs, kc, 2**(op - 1), 0, z1, r)
      call check(st.eq.0 .and. rel([z1(:, :, op)], [z(:, :, op)]).lt.1.0e-13_dp, &
           'one operator alone: '//'L nLK nK'(2*op - 1:2*op))
    end do

! Finished
    return
  end subroutine forced_order


!=========================================================================================
! L and K of (T, S) equal the transposes of L and K of (S, T) within 1e-7.

  subroutine reciprocity()
    implicit none

! Local variables
    complex(dp) :: z(3, 3, 4), zr(3, 3, 4)
    real(dp) :: r(3, 3, 2), xt(3, 6), xs(3, 6)
    integer :: st

    xt = cnodes(vt, bulge(1))
    xs = cnodes(vs, bulge(2))
    st = cblocks(xt, xs, kc, 5, 0, z, r) + cblocks(xs, xt, kc, 5, 0, zr, r)
    call check(st.eq.0, 'reciprocity: status')
    call check(rel([z(:, :, 1)], [transpose(zr(:, :, 1))]).lt.1.0e-7_dp, 'L is symmetric')
    call check(rel([z(:, :, 3)], [transpose(zr(:, :, 3))]).lt.1.0e-7_dp, 'K is symmetric')

! Finished
    return
  end subroutine reciprocity


!=========================================================================================
! Family of the unit-size triangle with vertices a, b, c, flat mid nodes.

  subroutine tri_family(a, b, c, fam)
    implicit none

! Parameters
    real(dp), intent(in) :: a(3), b(3), c(3)
    type(pm_cfamily), intent(out) :: fam

! Local variables
    real(dp) :: e3(1, 1, 1), e2(1, 1)
    integer :: st

    e3 = 0
    e2 = 0
    call pm_cfamily_set(cnodes([a, b, c], 0.05_dp), 1, 3, .true., e3, e2, fam, st)

! Finished
    return
  end subroutine tri_family


!=========================================================================================
! Classes of pairs with 3, 2, 1 shared vertices, at gap 0.1 and 0.4 diameter, and far by
! the sphere test; r of the gap pairs; the blocks of a near pair: status 0.

  subroutine classes()
    implicit none

! Local variables
    real(dp), parameter :: a(3) = [0.0_dp, 0.0_dp, 0.0_dp]
    real(dp), parameter :: b(3) = [1.0_dp, 0.0_dp, 0.0_dp]
    real(dp), parameter :: c(3) = [0.0_dp, 1.0_dp, 0.0_dp]
    real(dp), parameter :: d(3) = [1.0_dp, 1.0_dp, 0.0_dp]
    real(dp), parameter :: e(3) = [-1.0_dp, -1.0_dp, 0.0_dp]
    real(dp), parameter :: f(3) = [0.0_dp, -1.0_dp, 0.0_dp]
    type(pm_cfamily) :: ft, fs
    complex(dp) :: z(3, 3)
    real(dp) :: r, r4(3, 3), dm, up(3)
    integer :: kind, st

    dm = sqrt(2.0_dp)
    call tri_family(a, b, c, ft)
    call pm_cclassify(ft, ft, kind, r)
    call check(kind.eq.pm_ckind_self, 'three shared vertices: self')
    call tri_family(c, b, d, fs)
    call pm_cclassify(ft, fs, kind, r)
    call check(kind.eq.pm_ckind_edge, 'two shared vertices: edge')
    call tri_family(a, e, f, fs)
    call pm_cclassify(ft, fs, kind, r)
    call check(kind.eq.pm_ckind_vertex, 'one shared vertex: vertex')
    up = [0.0_dp, 0.0_dp, 0.1_dp*dm]
    call tri_family(a + up, b + up, c + up, fs)
    call pm_cclassify(ft, fs, kind, r)
    call pm_ctested_pair(ft, fs, cmplx(k, 0.0_dp, dp), 1, 0, z, z, z, z, r4, r4, st)
    call check(st.eq.0, 'near pair: status 0')
    call check(kind.eq.pm_ckind_near .and. abs(r - 0.1_dp).lt.1.0e-12_dp, &
         'gap 0.1 diameter: near, r = 0.1')
    up = [0.0_dp, 0.0_dp, 0.4_dp*dm]
    call tri_family(a + up, b + up, c + up, fs)
    call pm_cclassify(ft, fs, kind, r)
    call check(kind.eq.pm_ckind_far .and. abs(r - 0.4_dp).lt.1.0e-12_dp, &
         'gap 0.4 diameter: far, r = 0.4')
    up = [0.0_dp, 0.0_dp, 20.0_dp]
    call tri_family(a + up, b + up, c + up, fs)
    call pm_cclassify(ft, fs, kind, r)
    call check(kind.eq.pm_ckind_far .and. r.gt.4.0_dp .and. r.lt.20.0_dp/dm, &
         'sphere gap above 4 diameters: far without samples')

! Finished
    return
  end subroutine classes


!=========================================================================================
! Fast preset (order -1): orders of the table; blocks of a self, edge, vertex, far and
! near pair within 1e-3 of the frozen blocks and not equal to them; kd >= 4: frozen.

  subroutine fast_preset()
    implicit none

! Local variables
    complex(dp) :: z(3, 3, 4), zr(3, 3, 4)
    real(dp) :: r(3, 3, 2), rr(3, 3, 2), xt(3, 6), xs(3, 6), e
    integer :: st, sr, ic, op

    call check(pm_cfast_far(0.25_dp, 0.9_dp, 1).eq.14, 'far, r 0.25, kd 0.9')
    call check(pm_cfast_far(0.7_dp, 1.0_dp, 1).eq.8, 'far, r 0.7, kd 1')
    call check(pm_cfast_far(0.7_dp, 3.9_dp, 2).eq.10, 'far, r 0.7, kd 3.9, p 2')
    call check(pm_cfast_far(5.0_dp, 1.5_dp, 3).eq.8, 'far, r 5, kd 1.5, p 3')
    call check(pm_cfast_far(0.29_dp, 0.5_dp, 3).eq.20, 'far, r 0.29, p 3')
    do ic = 1, 5
      xt = xc(:, :, 1)
      xs = xc(:, :, min(ic, 3))
      if (ic.eq.4) xs = xs + spread([3.0_dp, 0.5_dp, 0.4_dp], 2, 6)
      if (ic.eq.5) call near_pair(xt, xs)
      st = cblocks(xt, xs, kc, 15, -1, z, r)
      sr = cblocks(xt, xs, kc, 15, 0, zr, rr)
      call check(st.eq.0 .and. sr.eq.0, 'fast preset: status')
      do op = 1, 4
        e = maxval(abs(z(:, :, op) - zr(:, :, op)))/ &
             max(maxval(abs(zr(:, :, 1))), maxval(abs(zr(:, :, op))))
        call check(e.lt.1.0e-3_dp .and. e.gt.1.0e-12_dp, &
             'fast preset, pair '//achar(48 + ic)//': '//'L nLK nK'(2*op - 1:2*op))
      end do
    end do
    st = cblocks(xc(:, :, 1), xc(:, :, 2), (4.0_dp, 0.0_dp), 15, -1, z, r)
    sr = cblocks(xc(:, :, 1), xc(:, :, 2), (4.0_dp, 0.0_dp), 15, 0, zr, rr)
    call check(st.eq.0 .and. sr.eq.0 .and. all(z.eq.zr), 'kd above 4: frozen orders')

! Finished
    return
  end subroutine fast_preset


!=========================================================================================
! Far corpus pair ic (RWG test; source RWG or, ic = 4, NXRWG): the four blocks at the
! frozen rule within 1e-6 of the collapsed rule 30 x 30 (largest entry of the block, at
! least 1e-3 of L).

  subroutine far_corpus(ic)
    implicit none

! Parameters
    integer, value :: ic

! Local variables
    complex(c_double_complex), target :: z(3, 3, 4, 2)
    real(c_double), target :: r(3, 3, 2)
    integer :: st(2), io, op
    real(dp) :: big

    do io = 1, 2
      st(io) = peakmom_eval_tested_pair_curved(fx(:, :, 1, ic), fx(:, :, 2, ic), &
           fk(ic)%re, fk(ic)%im, 1, merge(2, 1, ic.eq.4), 1, 3, 3, c_null_ptr, &
           c_null_ptr, c_null_ptr, c_null_ptr, 15, 30*(io - 1), c_loc(z(1, 1, 1, io)), &
           c_loc(z(1, 1, 2, io)), c_loc(z(1, 1, 3, io)), c_loc(z(1, 1, 4, io)), &
           c_loc(r(1, 1, 1)), c_loc(r(1, 1, 2)))
    end do
    call check(all(st.eq.0), 'far corpus pair: status')
    big = maxval(abs(z(:, :, 1, 2)))
    do op = 1, 4
      call check(maxval(abs(z(:, :, op, 1) - z(:, :, op, 2))).lt.1.0e-6_dp* &
           max(maxval(abs(z(:, :, op, 2))), 1.0e-3_dp*big), &
           'far corpus pair, frozen rule: '//'L nLK nK'(2*op - 1:2*op))
    end do

! Finished
    return
  end subroutine far_corpus


!=========================================================================================
! Frozen far rule degrees at the corners and band edges of handbook tab:cv-ffar.

  subroutine far_orders()
    implicit none

    call check(pm_cfar_degree(0.25_dp, 0.5_dp, 1, .false.).eq.26, 'r 0.25, kd 0.5: 26')
    call check(pm_cfar_degree(0.349_dp, 1.0_dp, 1, .false.).eq.24, 'r 0.349, kd 1: 24')
    call check(pm_cfar_degree(0.35_dp, 1.0_dp, 1, .false.).eq.22, 'r 0.35, kd 1: 22')
    call check(pm_cfar_degree(0.999_dp, 0.5_dp, 1, .false.).eq.17, 'r 0.999: 17')
    call check(pm_cfar_degree(1.0_dp, 0.5_dp, 1, .false.).eq.12, 'r 1: 12')
    call check(pm_cfar_degree(1.5_dp, 0.5_dp, 1, .false.).eq.10, 'r 1.5: 10')
    call check(pm_cfar_degree(5.0_dp, 2.0_dp, 1, .false.).eq.10, 'r 5, kd 2: 10')
    call check(pm_cfar_degree(5.0_dp, 2.01_dp, 1, .false.).eq.12, 'r 5, kd 2.01: 12')
    call check(pm_cfar_degree(5.0_dp, 4.01_dp, 1, .false.).eq.14, 'r 5, kd 4.01: 14')
    call check(pm_cfar_degree(5.0_dp, 8.01_dp, 1, .false.).eq.18, 'r 5, kd 8.01: 18')
    call check(pm_cfar_degree(5.0_dp, 16.0_dp, 1, .false.).eq.22, 'r 5, kd 16: 22')
    call check(pm_cfar_degree(0.29_dp, 0.5_dp, 3, .false.).eq.32, 'r 0.29, p 3: 32')
    call check(pm_cfar_degree(0.3_dp, 0.5_dp, 3, .false.).eq.28, 'r 0.3, p 3: 28')
    call check(pm_cfar_degree(0.5_dp, 2.0_dp, 3, .false.).eq.22, 'r 0.5, kd 2, p 3: 22')
    call check(pm_cfar_degree(5.0_dp, 0.5_dp, 2, .false.).eq.12, 'r 5, p 2: 12')
    call check(pm_cfar_degree(5.0_dp, 0.5_dp, 1, .true.).eq.14, 'r 5, rotated: 14')
    call check(pm_cfar_degree(5.0_dp, 12.01_dp, 2, .true.).eq.22, 'r 5, kd 12.01, rot')

! Finished
    return
  end subroutine far_orders


!=========================================================================================
! Status codes of pm_cfamily_set and pm_ctested_pair.

  subroutine status()
    implicit none

! Local variables
    type(pm_cfamily) :: ft, fs, f2
    complex(dp) :: z(3, 3)
    real(dp) :: x(3, 6), fh(2, 6, 3), dh(6, 3), r4(3, 3), nan
    integer :: st

    nan = ieee_value(nan, ieee_quiet_nan)
    fh = 1
    dh = 1
    x = cnodes(vt, bulge(1))
    call pm_cfamily_set(x, 0, 3, .false., fh, dh, ft, st)
    call check(st.eq.2, 'family: p = 0 is invalid')
    call pm_cfamily_set(x, 1, 21, .false., fh, dh, ft, st)
    call check(st.eq.2, 'family: nbf = 21 is invalid')
    call pm_cfamily_set(x, 2, 3, .true., fh, dh, ft, st)
    call check(st.eq.2, 'family: RWG with p = 2 is invalid')
    x(2, 5) = nan
    call pm_cfamily_set(x, 1, 3, .true., fh, dh, ft, st)
    call check(st.eq.3, 'family: NaN node')
    x = cnodes(vt, bulge(1))
    x(:, 3) = x(:, 2)
    call pm_cfamily_set(x, 1, 3, .true., fh, dh, ft, st)
    call check(st.eq.4, 'family: degenerate vertices')
    x = cnodes(vt, bulge(1))
    dh(2, 1) = nan
    call pm_cfamily_set(x, 1, 3, .false., fh, dh, ft, st)
    call check(st.eq.3, 'family: NaN table')
    dh = 1
    call pm_cfamily_set(x, 1, 3, .true., fh, dh, ft, st)
    call pm_cfamily_set(cnodes(vs, bulge(2)), 1, 3, .true., fh, dh, fs, st)
    call pm_cfamily_set(cnodes(vs, bulge(2)), 2, 3, .false., fh, dh, f2, st)
    call check(st.eq.0, 'family: tables of order 2')
    call pm_ctested_pair(ft, f2, cmplx(k, 0.0_dp, dp), 1, 0, z, z, z, z, r4, r4, st)
    call check(st.eq.2, 'pair: orders differ')
    call pm_ctested_pair(ft, fs, cmplx(k, 0.0_dp, dp), 16, 0, z, z, z, z, r4, r4, st)
    call check(st.eq.2, 'pair: ops = 16')
    call pm_ctested_pair(ft, fs, cmplx(k, 0.0_dp, dp), 1, 99, z, z, z, z, r4, r4, st)
    call check(st.eq.2, 'pair: order 99')
    call pm_ctested_pair(ft, fs, cmplx(nan, 0.0_dp, dp), 1, 0, z, z, z, z, r4, r4, st)
    call check(st.eq.3, 'pair: NaN k')
    call pm_ctested_pair(ft, fs, (0.0_dp, 0.0_dp), 1, 0, z, z, z, z, r4, r4, st)
    call check(st.eq.2, 'pair: L at k = 0')
    call pm_ctested_pair(ft, fs, (0.0_dp, 0.0_dp), 4, 0, z, z, z, z, r4, r4, st)
    call check(st.eq.0, 'pair: K at k = 0')

! Finished
    return
  end subroutine status


!=========================================================================================
! Status codes of the C entry: bad arguments 2, null outputs or tables 1.

  subroutine entry_status()
    implicit none

! Local variables
    complex(dp), target :: z(3, 3)
    real(dp), target :: r(3, 3)
    real(dp) :: xt(3, 6), xs(3, 6)
    type(c_ptr) :: pz, pr, nul

    xt = cnodes(vt, bulge(1))
    xs = cnodes(vs, bulge(2))
    pz = c_loc(z(1, 1))
    pr = c_loc(r(1, 1))
    nul = c_null_ptr
    call check(ent(xt, xs, 1, 1, 4, 1, pz, nul, nul).eq.2, 'entry: p = 4')
    call check(ent(xt, xs, 2, 1, 1, 1, pz, nul, nul).eq.2, 'entry: n x RWG family')
    call check(ent(xt, xs, 1, 1, 1, 1, nul, nul, nul).eq.1, 'entry: null L block')
    call check(ent(xt, xs, 1, 1, 1, 4, nul, pz, nul).eq.1, 'entry: null identity term')
    call check(ent(xt, xs, 0, 1, 1, 1, pz, nul, nul).eq.1, 'entry: null test tables')
    call check(ent(xt, xs, 1, 0, 1, 1, pz, nul, nul).eq.1, 'entry: null source tables')
    xs(:, 2) = xs(:, 1)
    call check(ent(xt, xs, 1, 1, 1, 4, nul, pz, pr).eq.4, 'entry: degenerate source')

! Finished
    return
  end subroutine entry_status


!=========================================================================================
! Entry status for nodes xt, xs, families fa, fb, order p, ops, blocks zl, zk and identity
! term r4.

  integer function ent(xt, xs, fa, fb, p, ops, zl, zk, r4)
    implicit none

! Parameters
    real(dp), intent(in) :: xt(3, 6), xs(3, 6)
    integer, value :: fa, fb, p, ops
    type(c_ptr), value :: zl, zk, r4

    ent = peakmom_eval_tested_pair_curved(xt, xs, k, 0.0_dp, fa, fb, p, 3, 3, &
         c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, ops, 0, zl, c_null_ptr, zk, &
         c_null_ptr, r4, c_null_ptr)

! Finished
    return
  end function ent

end program test_curved
