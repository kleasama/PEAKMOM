! Curved near class (handbook sec:cv-near): closest points of quadratic maps against
! closed forms; thin gaps (stacked paraboloid sheets, sphere shells) at frozen and fixed
! orders; near points and pairs at the frozen orders against literals of remainder 44
! (benchmark/curved/ prototype key); nearest point from a poor Newton start and by
! halved steps; pairs with an own truth (gen/pair_truth.py).
! Runs the checks named on the command line.

program test_cnear
! Constants
  use, intrinsic :: iso_c_binding, only: c_loc, c_null_ptr, c_double, c_double_complex
  use pm_kinds, only: dp, pi4
! Interfaces
  use pm_cnear, only: pm_cnear_closest, pm_cnear_line, pm_cnear_tri_dist
  use pm_api, only: peakmom_eval_point_curved, peakmom_eval_tested_pair_curved
  use pm_curved, only: pm_cfamily, pm_cfamily_set
  use pm_quadrature, only: pm_gauss_1d
  use test_common, only: check, check_lt, run_checks, cblocks, blocks_close, diameter

  implicit none

! Constant definitions
! Families of the entry.
  integer, parameter :: rwg = 1
! Test triangle (chord diameter 1) of the paraboloid sheets.
  real(dp), parameter :: vp(2, 3) = reshape([0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.5_dp, &
       0.866_dp], [2, 3])
! Sphere shells: unit directions (before scaling) of the test triangle.
  real(dp), parameter :: vh(3, 3) = reshape([0.3_dp, -0.2_dp, 1.0_dp, -0.25_dp, 0.35_dp, &
       1.0_dp, 0.35_dp, 0.3_dp, 1.0_dp], [3, 3])
! Near points: source 23 of the point corpus (sagitta / chord 0.14), points at true
! distance 0.002 to 0.03 diameter and one at sampled r 0.46; k |diameter| 12.
  real(dp), parameter :: px(3, 6) = reshape([ &
       5.6621263678843792e-01_dp, -2.1589021747008086e-01_dp, &
       2.0930704155317076e-01_dp, 2.9603530159050306e-01_dp, &
       -6.5724287646607382e-01_dp, 2.9617490611831188e-01_dp, &
       -4.1878487868329584e-01_dp, -3.8845873868560155e-01_dp, &
       1.8598015077674501e-01_dp, -6.1374788546396386e-02_dp, &
       -5.2285080757583768e-01_dp, 1.5796970404153768e-01_dp, &
       7.3713879052571041e-02_dp, -3.0217447807784120e-01_dp, &
       5.5143596164957891e-02_dp, 4.3112396918947049e-01_dp, &
       -4.3656654696807734e-01_dp, 2.1458118924254896e-01_dp], [3, 6])
  real(dp), parameter :: pp(3, 5) = reshape([ &
       2.1139827565051031e-01_dp, -2.7478904582930191e-01_dp, &
       7.2076330113463843e-02_dp, 1.0636939711124538e-01_dp, &
       -2.9629902048083034e-01_dp, 5.6612499136094063e-02_dp, &
       1.6122996081950056e-01_dp, -3.3660318279689982e-01_dp, &
       8.2581462465896496e-02_dp, -1.6827958363249615e-01_dp, &
       -3.4503920415512063e-01_dp, 7.8910628773710204e-02_dp, &
       7.3805400223572765e-02_dp, -5.0229865705306076e-01_dp, &
       -2.4526172514355121e-01_dp], [3, 5])
! Parts of the wavenumber k = pkr + i pki.
  real(dp), parameter :: pkr = 11.731101615709608_dp, pki = 2.510565829456438_dp
! Checksums sum w A, sum w Phi, sum w grad Phi, sum w C per point (w as mild_path of
! test_crot): near remainder 44 (r < 0.2) or collapsed far rule 40 x 40.
  complex(dp), parameter :: pref(4, 5) = reshape([ &
       (4.917197360103e-03_dp, 1.970684352042e-01_dp), &
       (-4.878208566868e-02_dp, 9.538465316178e-01_dp), &
       (-2.081474332487e+01_dp, -4.719658123928e+00_dp), &
       (3.055121942770e+00_dp, 1.051359273155e+00_dp), &
       (-1.138564552015e-03_dp, 8.094608166027e-02_dp), &
       (2.631874204542e-02_dp, 9.619317059855e-01_dp), &
       (-3.148768534512e+01_dp, -3.124297881723e+00_dp), &
       (2.308030326252e+00_dp, 3.226837319639e-01_dp), &
       (6.705267604237e-02_dp, 2.002223644303e-01_dp), &
       (5.487583397310e-01_dp, 1.506229709850e+00_dp), &
       (-3.460133580801e+01_dp, -2.100579771766e+00_dp), &
       (1.551661004852e+00_dp, 5.372175790050e-01_dp), &
       (4.075195404872e-03_dp, -2.421660385466e-02_dp), &
       (4.120098755598e-01_dp, 8.484853162136e-01_dp), &
       (7.863419513123e+00_dp, 4.604865729588e-01_dp), &
       (-5.395533672957e+00_dp, -8.380763475430e-01_dp), &
       (2.532025789090e-02_dp, -2.168860566368e-02_dp), &
       (9.467732725801e-02_dp, -3.525615063580e-01_dp), &
       (-6.278068671127e+00_dp, -4.732002837295e+00_dp), &
       (1.591291577440e-01_dp, -6.185268759498e-02_dp)], [4, 5])

! Newton start: random near pairs (sagitta / chord 0.11, 0.14; gap 0.1 diameter) where
! the nearest-point search meets a metric not positive definite: T, T' of the halving
! pair (k 8), then of the restart pair (k 0.5).
  real(dp), parameter :: nx(3, 6, 2, 2) = reshape([ &
       -1.9552497378905542e-01_dp, -3.4025509191060244e-01_dp, &
       -4.6876482472447806e-01_dp, 2.9606657688116852e-03_dp, &
       1.5989552525918782e-01_dp, -4.9211418462821975e-02_dp, &
       -5.8192941555971189e-01_dp, 3.1593757582653648e-01_dp, &
       1.7938854461639334e-01_dp, -2.9112092416382784e-01_dp, &
       2.3437206940928307e-01_dp, 6.3320787942637374e-02_dp, &
       -3.9052998636055353e-01_dp, 2.3180524863466487e-02_dp, &
       -1.8154050582217968e-01_dp, -1.0381284303979799e-01_dp, &
       -4.6620843275906675e-02_dp, -3.0735216015933448e-01_dp, &
       -5.2166092685215570e-01_dp, -4.2351306669401179e-01_dp, &
       -2.2353383763903384e-01_dp, -2.5346573553815482e-01_dp, &
       5.1285653475802065e-02_dp, -4.6473650444780301e-01_dp, &
       -8.5853278830196533e-01_dp, 3.8605783081220890e-01_dp, &
       -7.0427525552843573e-01_dp, -5.5605334606227486e-01_dp, &
       2.2827748534809045e-01_dp, -5.7094456648355152e-01_dp, &
       -6.8656412206007134e-01_dp, -7.1718394082400258e-02_dp, &
       -5.5561678054021413e-01_dp, -3.8433962611315936e-01_dp, &
       -2.1086840168400633e-01_dp, -3.8927942870282634e-01_dp, &
       3.2392818986915523e-01_dp, -4.3524255621306135e-01_dp, &
       1.8600499481920961e-02_dp, 5.6382239671347234e-01_dp, 2.6350567797183461e-01_dp, &
       5.0541277085500702e-01_dp, -1.0762594880932524e-01_dp, &
       -4.7466858045029986e-01_dp, 4.4017563804224796e-01_dp, &
       2.1509564019089317e-01_dp, -9.2666239843509884e-02_dp, &
       4.6048352790890823e-01_dp, 1.0454497490580918e-01_dp, &
       -4.4911857887469747e-01_dp, 2.2624244260992257e-01_dp, &
       4.3523677297265195e-01_dp, -7.5830950384488768e-02_dp, &
       2.5185622023351067e-01_dp, 2.3006670383593032e-02_dp, &
       -2.2124695150282331e-02_dp, 1.2397940583157010e+00_dp, &
       -2.6308132479057854e-02_dp, -4.3303654576661027e-01_dp, &
       5.2987058352474592e-01_dp, -8.7427714261394340e-01_dp, &
       -2.3599697294798706e-02_dp, 7.9834238111730604e-01_dp, &
       -4.7117073214165978e-01_dp, -2.9691529856097609e-01_dp, &
       7.0277808530903940e-01_dp, -4.4606875131971252e-01_dp, &
       -1.0188804974188702e-01_dp, 1.0608649252045912e+00_dp, &
       -2.3030859805594890e-02_dp, -3.2472489411766403e-01_dp, &
       9.4254571054017500e-01_dp], [3, 6, 2, 2])
  real(dp), parameter :: nk(2) = [8.0_dp, 0.5_dp]
! Checksums sum_ab z(a, b) (a + 0.37 b) of L, nL, K, nK at order 32 (halving) and 24
! (restart); a product rule of order 56 agrees within 2e-14.
  complex(dp), parameter :: nref(4, 2) = reshape([ &
       (9.613858499456e-02_dp, -6.771861890880e-02_dp), &
       (-4.482278438470e-02_dp, -1.104968840143e-02_dp), &
       (4.455517489045e-03_dp, -3.196187077725e-02_dp), &
       (-1.468189886934e-02_dp, -2.316041614363e-02_dp), &
       (-1.433661819431e+00_dp, 3.335591348713e+00_dp), &
       (3.895289646790e-03_dp, -5.640830275268e-02_dp), &
       (-2.596117533117e-04_dp, -3.622232908890e-05_dp), &
       (-1.897300068529e-03_dp, -9.509877244103e-05_dp)], [4, 2])

! Six nodes and a point where the step of the nearest-point search is halved 1, 5 and 2
! times (random triangles, chord diameter 1).
  real(dp), parameter :: hx(3, 7, 3) = reshape([ &
       -0.406_dp, 0.433_dp, 0.249_dp, -0.757_dp, 0.017_dp, 0.309_dp, -0.799_dp, &
       0.826_dp, -0.278_dp, -0.826_dp, 0.473_dp, 0.090_dp, -0.556_dp, 0.580_dp, &
       -0.086_dp, -0.550_dp, 0.192_dp, 0.231_dp, -0.715_dp, 0.619_dp, 0.166_dp, &
       -0.238_dp, -0.230_dp, 0.286_dp, 0.157_dp, 0.231_dp, 0.556_dp, -0.189_dp, &
       -0.111_dp, -0.318_dp, -0.090_dp, 0.120_dp, 0.125_dp, -0.174_dp, -0.203_dp, &
       -0.019_dp, 0.015_dp, -0.045_dp, 0.417_dp, -0.167_dp, 0.186_dp, 0.464_dp, &
       0.423_dp, -0.126_dp, -0.421_dp, -0.366_dp, -0.103_dp, -0.114_dp, 0.465_dp, &
       -0.637_dp, -0.269_dp, 0.007_dp, -0.405_dp, -0.298_dp, 0.470_dp, -0.360_dp, &
       -0.280_dp, 0.059_dp, -0.089_dp, -0.190_dp, 0.190_dp, -0.433_dp, -0.529_dp], &
       [3, 7, 3])

! Pairs of truth (gen/pair_truth.py): nodes of T, T'; |k| times the larger chord diameter;
! checksums sum w Z of L, nL, K, nK, source RWG, then n x RWG (w as near_points).
  character(len=*), parameter :: tn(11) = [character(len=6) :: 'beside', 'moved', &
       'cross', 'small', 'edge', 'bent', 'open45', 'open65', &
       'unlike', 'askew', 'askew2']
  real(dp), parameter :: tk(11) = [1.0_dp, 2.0_dp, 4.0_dp, 8.0_dp, 15.9_dp, &
       1.0_dp, 3.38_dp, 15.71_dp, 1.99_dp, 1.99_dp, 3.6_dp]
  real(dp), parameter :: tx(3, 6, 2, 11) = reshape([ &
       -0.7358_dp, 0.6757_dp, 0.0444_dp, -0.8402_dp, -0.2834_dp, 0.4623_dp, &
       -0.1779_dp, 0.4093_dp, 0.8949_dp, -0.5984_dp, 0.0740_dp, 0.7978_dp, &
       -0.5371_dp, 0.6378_dp, 0.5521_dp, -0.9263_dp, 0.2306_dp, 0.2978_dp, &
       0.0000_dp, 0.5257_dp, 0.8507_dp, 0.0000_dp, -0.5257_dp, 0.8507_dp, &
       0.8507_dp, 0.0000_dp, 0.5257_dp, 0.5000_dp, -0.3090_dp, 0.8090_dp, &
       0.5000_dp, 0.3090_dp, 0.8090_dp, 0.0000_dp, 0.0000_dp, 1.0000_dp, &
       0.1200_dp, 0.1300_dp, 0.0300_dp, 0.2500_dp, 0.7500_dp, 0.0200_dp, &
       0.7500_dp, 0.3500_dp, 0.1000_dp, 0.5000_dp, 0.5500_dp, 0.0600_dp, &
       0.4350_dp, 0.2400_dp, 0.0650_dp, 0.1850_dp, 0.4400_dp, 0.0250_dp, &
       0.0000_dp, 0.0000_dp, 0.0000_dp, -0.5700_dp, 0.8200_dp, 0.0000_dp, &
       -0.7100_dp, -0.1100_dp, 0.0000_dp, -0.5900_dp, 0.3200_dp, 0.0000_dp, &
       -0.2800_dp, -0.0600_dp, 0.0000_dp, -0.2700_dp, 0.4900_dp, 0.0000_dp, &
       0.0000_dp, 0.7500_dp, 0.0000_dp, 0.2500_dp, 0.7500_dp, 0.0000_dp, &
       0.1250_dp, 0.8750_dp, 0.0000_dp, 0.1875_dp, 0.8125_dp, 0.0000_dp, &
       0.0625_dp, 0.8125_dp, 0.0000_dp, 0.1250_dp, 0.7500_dp, 0.0000_dp, &
       0.2000_dp, 0.7500_dp, 0.0003_dp, 0.2000_dp, 0.5000_dp, 0.0003_dp, &
       0.3000_dp, 0.6250_dp, 0.0003_dp, 0.2500_dp, 0.5625_dp, 0.0003_dp, &
       0.2500_dp, 0.6875_dp, 0.0003_dp, 0.2000_dp, 0.6250_dp, 0.0003_dp, &
       0.0505_dp, 0.0487_dp, 0.0091_dp, 0.0451_dp, 0.0620_dp, 0.0070_dp, &
       0.0413_dp, 0.0340_dp, -0.0609_dp, 0.0435_dp, 0.0471_dp, -0.0269_dp, &
       0.0464_dp, 0.0400_dp, -0.0257_dp, 0.0478_dp, 0.0553_dp, 0.0083_dp, &
       0.1265_dp, -0.2479_dp, 0.1834_dp, 0.2515_dp, -0.1891_dp, 0.1384_dp, &
       -0.3780_dp, 0.4370_dp, -0.3218_dp, -0.0642_dp, 0.1259_dp, -0.0914_dp, &
       -0.1293_dp, 0.0929_dp, -0.0661_dp, 0.1866_dp, -0.2159_dp, 0.1590_dp, &
       0.0000_dp, 0.0000_dp, 0.0000_dp, 0.5176_dp, 0.0000_dp, 0.0000_dp, &
       0.2588_dp, 0.9659_dp, 0.0000_dp, 0.3882_dp, 0.4830_dp, 0.0000_dp, &
       0.1294_dp, 0.4830_dp, 0.0000_dp, 0.2588_dp, 0.0000_dp, 0.0000_dp, &
       0.5176_dp, 0.0000_dp, 0.0000_dp, 0.0000_dp, 0.0000_dp, 0.0000_dp, &
       0.2588_dp, -0.9659_dp, 0.0000_dp, 0.1294_dp, -0.4830_dp, 0.0000_dp, &
       0.3882_dp, -0.4830_dp, 0.0000_dp, 0.2588_dp, 0.0000_dp, 0.0000_dp, &
       0.3181_dp, -0.4851_dp, 0.4020_dp, -0.4812_dp, -1.5122_dp, 0.1746_dp, &
       -0.2317_dp, 0.3409_dp, 0.5263_dp, -0.3408_dp, -0.5515_dp, 0.1594_dp, &
       0.0445_dp, -0.0618_dp, 0.4017_dp, -0.0781_dp, -0.9874_dp, 0.2257_dp, &
       0.3181_dp, -0.4851_dp, 0.4020_dp, -0.2317_dp, 0.3409_dp, 0.5263_dp, &
       -0.2480_dp, -0.0388_dp, 0.1358_dp, -0.2417_dp, 0.1529_dp, 0.3294_dp, &
       0.0364_dp, -0.2635_dp, 0.2634_dp, 0.0445_dp, -0.0618_dp, 0.4017_dp, &
       0.0000_dp, 0.0000_dp, 0.0000_dp, 1.0000_dp, 0.0000_dp, 0.0000_dp, &
       -0.0817_dp, 0.8573_dp, 0.0000_dp, 0.4323_dp, 0.4258_dp, -0.0238_dp, &
       -0.0576_dp, 0.4307_dp, 0.0276_dp, 0.5102_dp, 0.0169_dp, -0.0020_dp, &
       1.0000_dp, 0.0000_dp, 0.0000_dp, 0.0000_dp, 0.0000_dp, 0.0000_dp, &
       0.8340_dp, -0.4732_dp, 0.0007_dp, 0.4058_dp, -0.2378_dp, 0.0123_dp, &
       0.9212_dp, -0.2284_dp, -0.0155_dp, 0.5102_dp, 0.0169_dp, -0.0020_dp, &
       0.0000_dp, 0.0000_dp, 0.0000_dp, 1.0000_dp, 0.0000_dp, 0.0000_dp, &
       0.6350_dp, 1.0371_dp, 0.0000_dp, 0.8294_dp, 0.5359_dp, -0.0302_dp, &
       0.3185_dp, 0.5390_dp, -0.0513_dp, 0.5106_dp, -0.0162_dp, 0.0131_dp, &
       1.0000_dp, 0.0000_dp, 0.0000_dp, 0.0000_dp, 0.0000_dp, 0.0000_dp, &
       0.5899_dp, 0.0324_dp, 0.7001_dp, 0.3023_dp, -0.0245_dp, 0.3679_dp, &
       0.8009_dp, -0.0158_dp, 0.3582_dp, 0.5106_dp, -0.0162_dp, 0.0131_dp, &
       0.3892_dp, -0.2200_dp, 0.1740_dp, 0.2847_dp, 0.3494_dp, 0.3193_dp, &
       -0.0721_dp, -0.5449_dp, 0.0493_dp, 0.1078_dp, -0.0863_dp, 0.1814_dp, &
       0.1685_dp, -0.3921_dp, 0.1189_dp, 0.3503_dp, 0.0815_dp, 0.2144_dp, &
       0.3892_dp, -0.2200_dp, 0.1740_dp, 0.4315_dp, -0.1908_dp, 0.1475_dp, &
       0.3463_dp, -0.1617_dp, 0.0783_dp, 0.3908_dp, -0.1780_dp, 0.1137_dp, &
       0.3662_dp, -0.1896_dp, 0.1292_dp, 0.4083_dp, -0.2030_dp, 0.1618_dp, &
       -0.0462_dp, 0.6395_dp, 0.3098_dp, 0.0235_dp, 0.0940_dp, 0.4208_dp, &
       0.1480_dp, -0.3404_dp, 0.2630_dp, 0.1273_dp, -0.1238_dp, 0.3286_dp, &
       0.0083_dp, 0.1179_dp, 0.2783_dp, -0.0176_dp, 0.3628_dp, 0.3693_dp, &
       -0.0462_dp, 0.6395_dp, 0.3098_dp, 0.0235_dp, 0.0940_dp, 0.4208_dp, &
       0.1480_dp, -0.3404_dp, 0.2630_dp, 0.1273_dp, -0.1238_dp, 0.3286_dp, &
       0.0083_dp, 0.1179_dp, 0.2783_dp, -0.0176_dp, 0.3628_dp, 0.3693_dp, &
       -0.2231_dp, -0.7822_dp, 0.3551_dp, -0.7053_dp, -0.1847_dp, -0.2769_dp, &
       -0.0447_dp, 0.0607_dp, -0.1525_dp, -0.3756_dp, -0.0437_dp, -0.1892_dp, &
       -0.1634_dp, -0.3326_dp, 0.0586_dp, -0.4574_dp, -0.3846_dp, 0.0491_dp, &
       -0.2231_dp, -0.7822_dp, 0.3551_dp, -0.4145_dp, 0.2519_dp, 0.9672_dp, &
       -0.0447_dp, 0.0607_dp, -0.1525_dp, -0.4179_dp, 0.1256_dp, 0.4175_dp, &
       -0.1634_dp, -0.3326_dp, 0.0586_dp, -0.4295_dp, -0.3299_dp, 0.6998_dp], &
       [3, 6, 2, 11])
  complex(dp), parameter :: tz(4, 2, 11) = reshape([ &
       (-3.162182160285e+00_dp, 1.787455270533e+00_dp), &
       (-4.692978602676e-03_dp, 5.425116544226e-02_dp), &
       (-1.432056715376e-03_dp, -4.924676915214e-04_dp), &
       (5.538905835844e-03_dp, 3.639369061615e-03_dp), &
       (-1.665653703106e-03_dp, 5.161806176366e-03_dp), &
       (-1.569316463576e-03_dp, 1.190453732999e-02_dp), &
       (6.460546123987e-04_dp, 2.370833366412e-03_dp), &
       (1.803701177019e-03_dp, 5.959091216020e-04_dp), &
       (-1.263428056255e+00_dp, 6.996219125762e-02_dp), &
       (1.263010591890e-02_dp, -2.892241189188e-02_dp), &
       (1.224937033844e-03_dp, 1.745199477424e-04_dp), &
       (-6.043596818039e-04_dp, 4.990434231787e-04_dp), &
       (7.719056375458e-02_dp, 8.222824262646e-03_dp), &
       (1.900405828598e-05_dp, -4.353969164655e-03_dp), &
       (-5.318290611966e-04_dp, -3.946027835705e-04_dp), &
       (-4.716879755987e-04_dp, -7.954717557870e-04_dp), &
       (-8.697313764594e-03_dp, -2.789650936137e-02_dp), &
       (1.182776157396e-03_dp, 4.373844281508e-03_dp), &
       (-2.013903186201e-05_dp, 9.140704417287e-07_dp), &
       (-3.552870706048e-05_dp, -6.514015720189e-06_dp), &
       (-1.236384945511e-03_dp, 3.091639058225e-03_dp), &
       (-4.496218373639e-03_dp, 1.420457136725e-03_dp), &
       (3.552870706048e-05_dp, 6.514015720189e-06_dp), &
       (-2.013903186201e-05_dp, 9.140704417287e-07_dp), &
       (-5.121449918460e-02_dp, 2.311235863220e-02_dp), &
       (-1.066536678323e-03_dp, -4.234922372023e-04_dp), &
       (3.108470635343e-03_dp, 4.457298478179e-04_dp), &
       (8.828822037048e-04_dp, 1.323874591208e-04_dp), &
       (4.447869987551e-04_dp, 1.553076546024e-04_dp), &
       (6.816136988798e-04_dp, -2.653394719881e-04_dp), &
       (-1.414284157289e-03_dp, -1.269871844614e-03_dp), &
       (-3.398431768033e-04_dp, -3.766885676060e-04_dp), &
       (-8.545978483767e-03_dp, -2.921007104296e-02_dp), &
       (3.603042048088e-03_dp, 4.244387512782e-03_dp), &
       (0.000000000000e+00_dp, 0.000000000000e+00_dp), &
       (0.000000000000e+00_dp, 0.000000000000e+00_dp), &
       (-1.177517973940e-03_dp, -4.656424468012e-03_dp), &
       (-7.474569831146e-03_dp, -2.258421202256e-02_dp), &
       (0.000000000000e+00_dp, 0.000000000000e+00_dp), &
       (0.000000000000e+00_dp, 0.000000000000e+00_dp), &
       (-4.149189495363e+00_dp, 2.175263799344e+01_dp), &
       (-5.776606556152e-03_dp, -1.094761901451e+00_dp), &
       (-5.603288739968e-01_dp, -3.505860203994e-04_dp), &
       (1.817386986433e-01_dp, -3.478159346910e-04_dp), &
       (-5.493780718081e-02_dp, 2.708725611161e-01_dp), &
       (7.438506297795e-05_dp, -5.649285118614e-03_dp), &
       (2.128788196001e-01_dp, 1.517634059117e-04_dp), &
       (4.000471254135e-01_dp, -9.844141396230e-04_dp), &
       (-2.027111592025e+00_dp, 1.059163079121e+00_dp), &
       (-2.356395834280e-02_dp, 9.104140904002e-01_dp), &
       (-2.094285788778e-03_dp, -6.420899569928e-04_dp), &
       (-6.385262925212e-03_dp, -2.428490416409e-05_dp), &
       (1.958224728325e-03_dp, 1.331015429378e-02_dp), &
       (-4.136849170503e-02_dp, 8.203546393206e-02_dp), &
       (-1.326307627283e-03_dp, 5.231721698963e-04_dp), &
       (1.508538324223e-03_dp, -1.946047806458e-03_dp), &
       (-4.505469848792e-02_dp, -1.867649440392e-02_dp), &
       (2.352783785371e-02_dp, -2.103336095148e-02_dp), &
       (-1.748145747212e-02_dp, -2.152051005703e-02_dp), &
       (7.248017035342e-02_dp, 1.659261442908e-01_dp), &
       (2.480048067147e-02_dp, 2.733134947695e-02_dp), &
       (-6.315851236401e-02_dp, -1.193406924847e-01_dp), &
       (3.244827030861e-02_dp, 1.728825296501e-01_dp), &
       (6.791981104452e-03_dp, 9.171462407971e-03_dp), &
       (-2.020381559687e-01_dp, 4.672436659971e-01_dp), &
       (-7.813308490031e-04_dp, 2.875636059571e-02_dp), &
       (1.754037122016e-04_dp, 9.690002359253e-06_dp), &
       (3.729000504997e-04_dp, 5.857973429263e-05_dp), &
       (1.675602682400e-03_dp, -4.062621867770e-03_dp), &
       (-4.524786366470e-06_dp, 6.672483795438e-04_dp), &
       (1.637278518460e-04_dp, 6.274070015581e-07_dp), &
       (3.684235956252e-04_dp, 3.861419967562e-05_dp), &
       (-1.599628963469e+00_dp, 6.817548540963e+00_dp), &
       (3.885404521671e-03_dp, -3.240579015830e-02_dp), &
       (-9.864572315194e-03_dp, 1.333215730913e-04_dp), &
       (-1.788216353788e-01_dp, -4.811127087500e-04_dp), &
       (3.506656592435e-02_dp, -9.174173912402e-02_dp), &
       (1.892956210428e-02_dp, 3.560484951753e-01_dp), &
       (-1.824047072691e-01_dp, -6.640848021200e-04_dp), &
       (-2.865216891413e-02_dp, -4.297966746830e-03_dp), &
       (-2.076774296225e+00_dp, 5.795413203976e-01_dp), &
       (-3.091366518740e-02_dp, 2.012148001371e-01_dp), &
       (-1.302237201214e-01_dp, -1.095056205573e-02_dp), &
       (-3.879358414341e-01_dp, -3.616868029469e-02_dp), &
       (-2.821031290907e-02_dp, -9.538552092917e-02_dp), &
       (5.440387752543e-02_dp, -1.107650459616e-01_dp), &
       (2.977495963427e-01_dp, 2.213130708757e-03_dp), &
       (-4.995402009456e-02_dp, 3.560789390088e-02_dp)], [4, 2, 11])

! Slim source (gen/pair_truth.py): nodes of T, T'; u of the p = 3 nodes, f = (u^3, 0) on
! both sides; Z of L, nL, K, nK.
  real(dp), parameter :: sx(3, 6, 2) = reshape([ &
       1.3832_dp, -1.2150_dp, -0.6121_dp, 1.3791_dp, -1.2380_dp, -0.6180_dp, &
       1.3785_dp, -1.2151_dp, -0.6122_dp, 1.3787_dp, -1.2266_dp, -0.6152_dp, &
       1.3808_dp, -1.2151_dp, -0.6122_dp, 1.3810_dp, -1.2264_dp, -0.6150_dp, &
       1.5193_dp, -0.5040_dp, -0.4281_dp, 1.3489_dp, -1.4581_dp, -0.6746_dp, &
       1.6407_dp, -0.5411_dp, -0.4340_dp, 1.4907_dp, -1.0024_dp, -0.5552_dp, &
       1.5838_dp, -0.5196_dp, -0.4302_dp, 1.4329_dp, -0.9772_dp, -0.5504_dp], [3, 6, 2])
  real(dp), parameter :: su(10) = [0, 3, 0, 2, 1, 0, 0, 1, 2, 1]/3.0_dp
  complex(dp), parameter :: sz(4) = [ &
       (-1.095033883316e-03_dp, 8.435643876143e-04_dp), &
       (-1.627363759626e-05_dp, 2.736765892490e-04_dp), &
       (2.129435927569e-06_dp, 1.565396057093e-07_dp), &
       (5.921688296055e-05_dp, 4.303842723646e-06_dp)]

  call run_checks(one)

contains

!=========================================================================================
! The check called name.

  subroutine one(name)
    implicit none

! Parameters
    character(len=*), intent(in) :: name

! Local variables
    integer :: i

    select case (name)
    case ('closest')
      call closest()
    case ('thin_sheets')
      call thin_sheets()
    case ('near_points')
      call near_points()
    case ('newton_halved')
      do i = 1, 3
        call newton_halved(i)
      end do
    case ('newton_start')
      call newton_start()
    case ('truth')
      call truth()
    case ('slim_source')
      call slim_source()
    case default
      call check(.false., 'unknown check '//name)
    end select

! Finished
    return
  end subroutine one


!=========================================================================================
! Nodes (3, 6) of the flat triangle v (2, 3) moved by s, lifted to z = c (x^2 + y^2) + z0.

  pure function pnodes(v, s, c, z0) result(x)
    implicit none

! Parameters
    real(dp), intent(in) :: v(2, 3), s(2)
    real(dp), value :: c, z0
    real(dp) :: x(3, 6)

! Local variables
    integer :: l

    do l = 1, 3
      x(1:2, l) = v(:, l) + s
      x(1:2, 3 + l) = (v(:, mod(l, 3) + 1) + v(:, mod(l + 1, 3) + 1))/2 + s
    end do
    x(3, :) = c*(x(1, :)**2 + x(2, :)**2) + z0

! Finished
    return
  end function pnodes


!=========================================================================================
! Nodes (3, 6) on the sphere of radius r of the triangle vh turned by t about z.

  pure function snodes(r, t) result(x)
    implicit none

! Parameters
    real(dp), value :: r, t
    real(dp) :: x(3, 6)

! Local variables
    real(dp) :: y(3, 6), rz(3, 3)
    integer :: l

    do l = 1, 3
      y(:, l) = vh(:, l)
      y(:, 3 + l) = (vh(:, mod(l, 3) + 1) + vh(:, mod(l + 1, 3) + 1))/2
    end do
    rz = reshape([cos(t), -sin(t), 0.0_dp, sin(t), cos(t), 0.0_dp, 0.0_dp, 0.0_dp, &
         1.0_dp], [3, 3])
    do l = 1, 6
      x(:, l) = r*matmul(transpose(rz), y(:, l))/norm2(y(:, l))
    end do

! Finished
    return
  end function snodes


!=========================================================================================
! Closest points against closed forms within 1e-12: point on the axis of a paraboloid
! patch (foot at the apex); point beside a flat triangle (foot on edge 1); two skew
! segments.  Sphere patch: edge curve; points inside and beside it against samples.

  subroutine closest()
    implicit none

! Local variables
    integer, parameter :: ns = 400
    type(pm_cfamily) :: fam
    real(dp) :: x(3, 6), p(3, 6), q(3, 6), d, r(2), s(2), t(2), e3(1, 1, 1), e2(1, 1)
    real(dp) :: y(3), ds, u, v
    integer :: st, i, iu, iv

    ! Apex (0, 0) at barycentric (0.25, 0.5, 0.25) of the moved triangle.
    x = pnodes(vp, [-0.5_dp, -0.433_dp], 0.4_dp, 0.0_dp)
    call pm_cfamily_set(x, 1, 3, .true., e3, e2, fam, st)
    call pm_cnear_tri_dist(fam%c, [0.0_dp, 0.0_dp, 0.3_dp], d, r)
    call check_lt([abs(d - 0.3_dp), abs(r - [0.25_dp, 0.5_dp])], 1.0e-12_dp, &
         'closest: paraboloid apex')
    x = pnodes(vp, [0.0_dp, 0.0_dp], 0.0_dp, 0.0_dp)
    call pm_cfamily_set(x, 1, 3, .true., e3, e2, fam, st)
    call pm_cnear_tri_dist(fam%c, [0.5_dp, -0.2_dp, 0.1_dp], d, r)
    call check_lt([abs(d - sqrt(0.05_dp)), abs(r - [0.5_dp, 0.0_dp])], 1.0e-12_dp, &
         'closest: beside an edge')
    p = 0
    p(:, 2) = [1.0_dp, 0.0_dp, 0.0_dp]
    q = 0
    q(:, 1) = [0.3_dp, -0.5_dp, 0.2_dp]
    q(:, 2) = [0.0_dp, 1.0_dp, 0.0_dp]
    call pm_cnear_closest(p, 1, q, 1, s, t, d)
    call check_lt([abs(d - 0.2_dp), abs(s(1) - 0.3_dp), abs(t(1) - 0.5_dp)], 1.0e-12_dp, &
         'closest: skew segments')
    ! Shell patch: edge 3 (u = 0) as a curve; points inside and outside the patch
    ! against samples of step 1 / ns (bound: step^2).
    x = snodes(1.0_dp, 0.0_dp)
    call pm_cfamily_set(x, 1, 3, .true., e3, e2, fam, st)
    call pm_cnear_line(fam%c, [0.0_dp, 0.0_dp], [0.0_dp, 1.0_dp], q)
    call check_lt(norm2(q(:, 1) + 0.4_dp*(q(:, 2) + 0.4_dp*q(:, 4)) - &
         (fam%c(:, 1) + 0.4_dp*(fam%c(:, 3) + 0.4_dp*fam%c(:, 6)))), 1.0e-14_dp, &
         'closest: edge curve')
    do i = 1, 2
      y = [0.02_dp, 0.05_dp, 0.95_dp]
      if (i.eq.2) y = [0.6_dp, 0.0_dp, 1.1_dp]
      call pm_cnear_tri_dist(fam%c, y, d, r)
      ds = huge(ds)
      do iu = 0, ns
        do iv = 0, ns - iu
          u = real(iu, dp)/ns
          v = real(iv, dp)/ns
          ds = min(ds, norm2(fam%c(:, 1) + u*(fam%c(:, 2) + u*fam%c(:, 4) + &
               v*fam%c(:, 5)) + v*(fam%c(:, 3) + v*fam%c(:, 6)) - y))
        end do
      end do
      call check_lt(d, ds + 1.0e-14_dp, 'closest: shell patch, point '//achar(48 + i), &
           also=d.gt.ds - 1.0_dp/ns**2)
    end do

! Finished
    return
  end subroutine closest


!=========================================================================================
! Thin gaps at |k| diameter 2: stacked paraboloid sheets (gap 0.0019 diameter; the chord
! triangles cross), sphere shells of radius ratio 1.01 and 1.002, the source turned by
! 0.15 about z.  Frozen within 1e-6 and order 12 within 1e-9 of order 24 (chord centres:
! 3e-5).

  subroutine thin_sheets()
    implicit none

! Local variables
    character(len=*), parameter :: what(5) = [character(len=12) :: 'paraboloid', &
         'shell 1.01', 'shell 1.002', 'turned 1.01', 'turned 1.002']
    complex(dp) :: z0(3, 3, 4), z12(3, 3, 4), zr(3, 3, 4), kk
    real(dp) :: xt(3, 6), xs(3, 6), r(3, 3, 2)
    integer :: ig, st, s12, sr

    do ig = 1, 5
      xt = snodes(1.0_dp, 0.0_dp)
      xs = snodes(merge(1.01_dp, 1.002_dp, mod(ig, 2).eq.0), &
           merge(0.0_dp, 0.15_dp, ig.le.3))
      if (ig.eq.1) then
        xt = pnodes(vp, [0.0_dp, 0.0_dp], 0.15_dp, 0.0_dp)
        xs = pnodes(vp, [0.3_dp, 0.2_dp], 0.15_dp, 0.002_dp)
      end if
      kk = cmplx(2/diameter(xt, xs), 0.0_dp, dp)
      st = cblocks(xt, xs, kk, 15, 0, z0, r)
      s12 = cblocks(xt, xs, kk, 15, 12, z12, r)
      sr = cblocks(xt, xs, kk, 15, 24, zr, r)
      call blocks_close(st + s12 + sr, z0, zr, 1.0e-6_dp, 1.0e-3_dp, &
           'thin gap, frozen: '//what(ig))
      call blocks_close(st + s12 + sr, z12, zr, 1.0e-9_dp, 1.0e-3_dp, &
           'thin gap, order 12: '//what(ig))
    end do

! Finished
    return
  end subroutine thin_sheets


!=========================================================================================
! Frozen point potentials of RWG on a strongly curved source at |k| diameter 12: checksums
! within 3e-7 of the literals per point and pair of groups (A, Phi), (grad Phi, C).

  subroutine near_points()
    implicit none

! Local variables
    complex(c_double_complex), target :: a(3, 3, 5), phi(3, 5), g(3, 3, 5), c(3, 3, 5)
    complex(dp) :: s(4)
    real(dp) :: wv(3, 3), sc
    integer :: st, i, j, q

    do j = 1, 3
      do i = 1, 3
        wv(i, j) = i + 3*j - 3
      end do
    end do
    st = peakmom_eval_point_curved(px, pkr, pki, rwg, 1, 3, c_null_ptr, c_null_ptr, &
         5, pp, 0, a, phi, g, c)
    do q = 1, 5
      s = [sum(wv*a(:, :, q)), sum(wv(1, :)*phi(:, q)), sum(wv*g(:, :, q)), &
           sum(wv*c(:, :, q))]
      do j = 1, 3, 2
        sc = max(abs(pref(j, q)), abs(pref(j + 1, q)))
        call check_lt(max(abs(s(j) - pref(j, q)), abs(s(j + 1) - pref(j + 1, q))), &
             3.0e-7_dp*sc, 'near points: point '//achar(48 + q)//', '// &
             merge('A, Phi      ', 'grad Phi, C ', j.eq.1), st)
      end do
    end do

! Finished
    return
  end subroutine near_points

!=========================================================================================
! Phi and grad Phi of the RWG at the point hx(:, 7, i), k = 2, against a 40 x 40 collapsed
! Gauss rule of 2 l g and 2 l grad g over the unit triangle, l the length of the edge.

  subroutine newton_halved(i)
    implicit none

! Parameters
    integer, value :: i

! Local variables
    integer, parameter :: n = 40
    complex(dp) :: a(3, 3, 1), phi(3, 1), dphi(3, 3, 1), c(3, 3, 1), s(4), g
    real(dp) :: x(3, 6), t(n), w(n), u, v, b, d(3), r, l, e
    integer :: st, sg, iu, iv, j

    x = hx(:, 1:6, i)
    st = peakmom_eval_point_curved(x, 2.0_dp, 0.0_dp, rwg, 1, 3, c_null_ptr, c_null_ptr, &
         1, hx(:, 7:7, i), 0, a, phi, dphi, c)
    call pm_gauss_1d(n, t, w, sg)
    s = 0
    do iu = 1, n
      do iv = 1, n
        u = t(iu)
        v = t(iv)*(1 - u)
        b = 1 - u - v
        d = hx(:, 7, i) - matmul(x, [b*(2*b - 1), u*(2*u - 1), v*(2*v - 1), 4*u*v, &
             4*v*b, 4*b*u])
        r = norm2(d)
        g = w(iu)*w(iv)*(1 - u)*2*exp((0.0_dp, 2.0_dp)*r)/(pi4*r)
        s = s + g*[(1.0_dp, 0.0_dp), ((0.0_dp, 2.0_dp) - 1/r)*d/r]
      end do
    end do
    e = 0
    do j = 1, 3
      l = norm2(x(:, mod(j, 3) + 1) - x(:, mod(j + 1, 3) + 1))
      e = max(e, abs(phi(j, 1) - l*s(1))/abs(l*s(1)), &
           maxval(abs(dphi(:, j, 1) - l*s(2:4)))/maxval(abs(l*s(2:4))))
    end do
    call check_lt(e, 1.0e-9_dp, 'nearest point by halved steps: Phi and grad Phi '// &
         'against a product rule', st + sg)

! Finished
    return
  end subroutine newton_halved


!=========================================================================================
! Nearest point from a poor start (handbook eq:cv-newton): status 0; checksums of the
! frozen blocks within 1e-8, fast within 1e-5 of the literals nref.

  subroutine newton_start()
    implicit none

! Local variables
    character(len=*), parameter :: what(2) = [character(len=7) :: 'halving', 'restart']
    complex(dp) :: z(3, 3, 4), s, kk
    real(dp) :: r(3, 3, 2), wv(3, 3), tol, sc
    integer :: ig, io, op, st

    do op = 1, 3
      wv(op, :) = op + 0.37_dp*[1, 2, 3]
    end do
    do ig = 1, 2
      kk = cmplx(nk(ig), 0.0_dp, dp)
      do io = 0, -1, -1
        st = cblocks(nx(:, :, 1, ig), nx(:, :, 2, ig), kk, 15, io, z, r)
        tol = merge(1.0e-8_dp, 1.0e-5_dp, io.eq.0)
        do op = 1, 4
          s = sum(wv*z(:, :, op))
          sc = max(abs(nref(op, ig)), 1.0e-3_dp*abs(nref(1, ig)))
          call check_lt(abs(s - nref(op, ig)), tol*sc, 'Newton start, '// &
               merge('frozen', 'fast  ', io.eq.0)//': '//what(ig)//': '// &
               'L nLK nK'(2*op - 1:2*op), st)
        end do
      end do
    end do

! Finished
    return
  end subroutine newton_start


!=========================================================================================
! Frozen orders on the pairs tx against tz: outer points far beside T', moved mid nodes, a
! near edge at the farthest vertex, a small test triangle, a short common edge, a wedge
! smaller at the surfaces than at the chords, open edge pairs with moved mid nodes.

  subroutine truth()
    implicit none

! Local variables
    complex(dp) :: z(3, 3, 4), s
    real(dp) :: r(3, 3, 2), w(3, 3)
    integer :: ip, is, op, st

    w = reshape([(real(op, dp), op = 1, 9)], [3, 3])
    do ip = 1, size(tk)
      do is = 1, 2
        st = cblocks(tx(:, :, 1, ip), tx(:, :, 2, ip), cmplx(tk(ip)/diameter(tx(:, :, 1, &
             ip), tx(:, :, 2, ip)), 0.0_dp, dp), 15, 0, z, r, is)
        do op = 1, 4
          s = sum(w*z(:, :, op))
          call check_lt(abs(s - tz(op, is, ip)), &
               3.0e-7_dp*max(sum(w*abs(z(:, :, op))), 1.0e-3_dp*sum(w*abs(z(:, :, 1)))), &
               'truth, '//trim(tn(ip))//', source '//achar(48 + is)//': '// &
               'L nLK nK'(2*op - 1:2*op), st)
        end do
      end do
    end do

! Finished
    return
  end subroutine truth


!=========================================================================================
! Frozen orders at p = 3 on a small test triangle beside a slim curved source: the series
! of the extraction converges too slowly there.

  subroutine slim_source()
    implicit none

! Local variables
    complex(c_double_complex), target :: z(1, 1, 4)
    real(c_double), target :: fh(2, 10), dh(10), r(1, 1)
    real(dp) :: k
    integer :: op, st

    fh(1, :) = su**3
    fh(2, :) = 0
    dh = 3*su**2
    k = 15.9_dp/diameter(sx(:, :, 1), sx(:, :, 2))
    st = peakmom_eval_tested_pair_curved(sx(:, :, 1), sx(:, :, 2), k, 0.0_dp, 0, 0, &
         3, 1, 1, c_loc(fh), c_loc(dh), c_loc(fh), c_loc(dh), 15, 0, c_loc(z(1, 1, 1)), &
         c_loc(z(1, 1, 2)), c_loc(z(1, 1, 3)), c_loc(z(1, 1, 4)), c_loc(r), c_loc(r))
    do op = 1, 4
      call check_lt(abs(z(1, 1, op) - sz(op)), 3.0e-7_dp*abs(sz(op)), 'slim source: '// &
           'L nLK nK'(2*op - 1:2*op), st)
    end do

! Finished
    return
  end subroutine slim_source

end program test_cnear
