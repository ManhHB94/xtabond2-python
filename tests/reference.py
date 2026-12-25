"""Reference values from Stata xtabond2 3.7.0 runs on abdata."""
from xtabond2 import gmm, iv

YV = "yr1980-yr1984"
S = "n L.n L(0/1).(w k) " + YV
mhb_g = lambda **k: gmm("L.n w k", **k)
mhb_i = lambda **k: iv(YV, **k)
def mhb_base(**o):
    g = dict(gmmstyle=[mhb_g()], ivstyle=[mhb_i()]); g.update(o); return g
mhb_c = lambda **o: mhb_base(gmmstyle=[mhb_g(collapse=True)], **o)
NL = ['L.n', 'w', 'L.w', 'k', 'L.k']
T = {}
def mhb_t(name, kw, b=None, se=None, stat=None, j=None, sar=None, han=None, ar=None, diff=None, spec=S, cons=None):
    T[name] = dict(kw=kw, spec=spec, b=b, se=se, stat=stat, j=j, sar=sar, han=han, ar=ar, diff=diff, cons=cons)

full1 = dict(b=[.912497,-.5006393,.2885864,.3806308,-.3082088], se=[.0289214,.1595545,.1290876,.0634291,.0637297])
full1d = [(93,103.58,23,24.31),(111,123.64,5,4.25)]
col = [.9135456,-.5565781,.2894029,.3347545,-.1864163]
colse = [.0694778,.1303284,.1404784,.0651684,.0845265]
colnr = [.0528347,.0963803,.0452464,.0251161,.0427725]
coldS = [(18,35.66,3,11.79),(16,38.72,5,8.73)]
dg = [.5847306,-.7204875,.2072654,.3839347,-.0766793]

mhb_t('01', dict(gmmstyle=[mhb_g()], ivstyle=[mhb_i(passthru=True)], noleveleq=True, small=True), b=dg,
  se=[.0526328,.0807712,.0500393,.052686,.0343085], stat=207.78, j=103, sar=204.53, ar=[-7.33,-.51], diff=[(88,179.89,5,24.64)])
mhb_t('02', mhb_base(ivstyle=[mhb_i(mz=True)], robust=True, twostep=True, small=True, h=2),
  b=[.8207551,-.591436,.2690367,.3461122,-.1913082], se=[.0610525,.1442724,.1042521,.0693603,.0710713],
  cons=(1.263666,.3203377), stat=1500.51, j=127, sar=292.07, han=126.00, ar=[-4.12,-.46], diff=[(93,104.53,23,21.47),(111,123.34,5,2.65)])
mhb_t('03', mhb_base(robust=True, twostep=True, small=True), spec="n L(1/2).n L(0/1).w L(0/2).(k ys) "+YV,
  cons=(.6392791,1.000577), stat=4027.73, j=120, sar=188.83, han=104.62, ar=[-3.32,-.88], diff=[(83,88.35,21,16.26),(99,99.66,5,4.96)])
mhb_t('04', mhb_c(level=90), b=col, se=colnr, cons=(.9766383,.2795932), stat=108099.47, j=32, sar=47.45, ar=[-8.40,-.51], diff=coldS)
mhb_t('06', mhb_c(noconstant=True), b=[.9007499,-.2963607,.3532583,.3493639,-.1783083], se=[.051973,.0548055,.0421408,.0239889,.0430271],
  stat=73935.63, j=31, sar=48.04, ar=[-8.17,-.43], diff=[(18,35.82,3,12.23),(16,41.44,5,6.60)])
mhb_t('07', mhb_c(small=True), b=col, se=[.053226,.097094,.0455814,.0253021,.0430893], cons=(.9766383,.2816636), stat=10651.61, j=32, sar=47.45, ar=[-8.36,-.50], diff=coldS)
mhb_t('08', mhb_base(robust=True), **full1, cons=(.7778641,.2141157), stat=49401.00, j=127, sar=259.40, han=127.89, ar=[-4.30,-.43], diff=full1d)
mhb_t('09', mhb_base(twostep=True), b=[.9137036,-.5015525,.2920097,.3796843,-.3063563], se=[.0046518,.0065342,.0070856,.0079209,.0086178],
  cons=(.7701711,.0341342), stat=3.58e6, j=127, sar=259.40, han=127.89, ar=[-4.23,-.46], diff=full1d)
mhb_t('10', mhb_base(twostep=True, robust=True), se=[.0313327,.1646919,.1231136,.0673233,.0669349], cons=(.7701711,.2262843),
  stat=46001.03, j=127, sar=259.40, han=127.89, ar=[-4.18,-.46], diff=full1d)
mhb_t('11', mhb_base(h=1), b=[.6931068,-.5703772,.3001098,.3369349,-.1055025], se=[.0619372,.0960982,.0545681,.0337276,.046017],
  cons=(1.275226,.2945876), stat=30676.26, j=127, sar=109.16, ar=[-6.11,-.24], diff=[(93,62.22,23,46.93),(111,100.90,5,8.26)])
mhb_t('12', mhb_base(h=2), b=[.8169949,-.5892842,.2630937,.3451987,-.1929708], se=[.0310612,.0507721,.0314895,.0175984,.025358],
  cons=(1.275371,.1506137), stat=122312.09, j=127, sar=292.07, ar=[-9.32,-.44], diff=[(93,170.04,23,122.03),(111,270.98,5,21.09)])
mhb_t('13', mhb_base(h=3), b=full1['b'], se=[.0191139,.0514591,.041417,.0229524,.0274209], cons=(.7778641,.1244888),
  stat=117051.47, j=127, sar=259.40, ar=[-10.09,-.42], diff=[(93,168.30,23,91.09),(111,253.24,5,6.16)])
mhb_t('15', mhb_base(artests=4), ar=[-10.09,-.42,.86,-2.37])
mhb_t('16', mhb_base(nodiffsargan=True), ar=[-10.09,-.42], sar=259.40, diff=[])
mhb_t('17', mhb_base(noleveleq=True, robust=True, small=True), b=dg, se=[.0960053,.1241013,.0867848,.0862641,.0652987],
  stat=97.32, j=103, sar=204.53, han=102.38, ar=[-5.34,-.47], diff=[(88,96.99,5,5.40)])
mhb_t('18', mhb_base(noleveleq=True, orthogonal=True, robust=True, small=True), b=[.5619711,-.7198097,.1990954,.3843994,-.097839],
  se=[.0977627,.1280463,.0839472,.0855355,.0673534], stat=90.07, j=103, sar=160.65, han=107.15, ar=[-5.43,-.46], diff=[(88,98.62,5,8.53)])
mhb_t('19', mhb_base(ivstyle=[mhb_i(passthru=True)], noleveleq=True), b=dg, se=[.0522812,.0802316,.049705,.0523341,.0340793],
  stat=2105.81, j=103, sar=204.53, ar=[-7.34,-.52], diff=[(88,179.89,5,24.64)])
mhb_t('20', mhb_base(orthogonal=True, robust=True, twostep=True), b=[.9221207,-.4964366,.2949364,.3855592,-.3174772],
  se=[.0279575,.1580207,.1289982,.0639326,.0670033], cons=(.7326942,.1993308), stat=48013.37, j=127, sar=239.08, han=126.68,
  ar=[-4.20,-.47], diff=[(93,104.26,23,22.41),(111,125.43,5,1.25)])
mhb_t('21', mhb_base(gmmstyle=[mhb_g(orthogonal=True, laglimits=(1,2))], orthogonal=True, noleveleq=True, robust=True),
  b=[.2407239,-.901877,-.0748143,.3766577,.0898847], se=[.1523697,.2087386,.1210439,.1320966,.0782516],
  stat=489.57, j=38, sar=47.51, han=32.61, ar=[-.97,-.93], diff=[(23,27.52,5,5.08)])
mhb_t('22', mhb_base(gmmstyle=[mhb_g(laglimits=(1,None))], robust=True), **full1, stat=49401.00, j=127, sar=259.40, han=127.89, ar=[-4.30,-.43], diff=full1d)
mhb_t('23', mhb_base(gmmstyle=[mhb_g(laglimits=(2,4))], robust=True), b=[.9173415,-.5541666,.4083559,.4780674,-.401514],
  se=[.0298542,.1607885,.1490695,.0571987,.0593851], cons=(.5602924,.2211827), stat=64318.13, j=77, sar=114.81, han=81.21,
  ar=[-5.01,-.31], diff=[(46,51.20,20,30.01),(61,72.84,5,8.37)])
mhb_t('24', mhb_base(gmmstyle=[mhb_g(laglimits=(1,1))], robust=True), b=[.9247372,-.5693738,.2772776,.3648417,-.2812984],
  se=[.0458418,.1705418,.1212589,.0670975,.0760407], cons=(1.017641,.3118322), stat=32911.37, j=50, sar=129.20, han=59.49,
  ar=[-4.33,-.49], diff=[(16,28.99,23,30.50),(34,49.06,5,10.44)])
mhb_t('25', mhb_c(robust=True), b=col, se=colse, cons=(.9766383,.4223274), stat=13586.94, j=32, sar=47.45, han=26.31, ar=[-4.37,-.51],
  diff=[(18,23.10,3,3.20),(16,21.83,5,4.48)])
mhb_t('26', mhb_base(gmmstyle=[mhb_g(equation='diff')], robust=True), b=[.7706896,-.6904677,.2817096,.4612977,-.1606217],
  se=[.0995892,.1647091,.1076997,.0845682,.0715167], cons=(1.635638,.5226392), stat=5857.66, j=104, sar=190.60, han=103.35,
  ar=[-4.97,-.31], diff=[(88,101.02,5,2.33)])
mhb_t('27', mhb_base(gmmstyle=[mhb_g(equation='level')], ivstyle=[mhb_i(equation='level')], robust=True), b=[.9374593,-.6245216,.5388417,.5096686,-.460919],
  se=[.0226498,.1483658,.1568999,.060276,.0663696], cons=(.3352014,.1314158), stat=88374.22, j=83, sar=118.24, han=76.24,
  ar=[-5.51,-.24], diff=[(67,73.82,5,2.42)])
mhb_t('28', mhb_base(gmmstyle=[mhb_g(split=True)], robust=True), **full1, stat=49401.00, j=127, sar=259.40, han=127.89, ar=[-4.30,-.43],
  diff=[(93,103.58,23,24.31),(18,25.57,98,102.32),(93,103.58,23,24.31),(111,123.64,5,4.25)])
mhb_t('29', mhb_base(gmmstyle=[mhb_g(equation='level', passthru=True, laglimits=(1,None))], ivstyle=[mhb_i(equation='level')], robust=True),
  b=[.9584187,-.5596852,.4899265,.5082732,-.4737968], se=[.0094104,.1019052,.0992704,.0697121,.0713169], cons=(.2570189,.0490617),
  stat=299427.42, j=106, sar=154.49, han=108.76, ar=[-5.46,-.30], diff=[(90,104.33,5,4.43)])
mhb_t('30', mhb_base(gmmstyle=[mhb_g(orthogonal=True, laglimits=(1,3))], orthogonal=True, noleveleq=True, robust=True),
  b=[.3031167,-.8588324,-.0394884,.3815412,.0616352], se=[.1385989,.1601734,.1178679,.1322665,.0751822],
  stat=551.34, j=50, sar=63.20, han=43.93, ar=[-1.64,-.86], diff=[(35,34.74,5,9.19)])
mhb_t('31', mhb_base(ivstyle=[mhb_i(equation='both')], robust=True), **full1, j=127, sar=259.40, han=127.89, ar=[-4.30,-.43], diff=full1d)
mhb_t('32', mhb_base(ivstyle=[mhb_i(equation='diff')], noleveleq=True, robust=True), b=dg, se=[.0950861,.1229131,.0859539,.0854382,.0646735],
  stat=992.07, j=103, sar=204.53, han=102.38, ar=[-5.34,-.47], diff=[(88,96.99,5,5.40)])
mhb_t('33', mhb_base(ivstyle=[mhb_i(equation='level')], robust=True), b=[.9133607,-.4881952,.2928922,.3818521,-.3097076],
  se=[.0288653,.160273,.1299698,.0631339,.0636599], cons=(.7244471,.2044054), stat=53464.95, j=127, sar=262.79, han=128.69,
  ar=[-4.30,-.43], diff=[(93,104.17,23,24.53),(111,124.06,5,4.63)])
mhb_t('34', mhb_base(ivstyle=[mhb_i(equation='diff', passthru=True)], noleveleq=True, robust=True), b=dg, stat=992.07, j=103, sar=204.53, han=102.38, ar=[-5.34,-.47], diff=[(88,96.99,5,5.40)])
mhb_t('35', mhb_base(ivstyle=[mhb_i(mz=True)], robust=True), **full1, stat=49401.00, j=127, sar=259.40, han=127.89, ar=[-4.30,-.43], diff=full1d)
mhb_t('36', dict(gmmstyle=[gmm('L.n'), gmm('w k', collapse=True)], ivstyle=[iv('yr1980-yr1982'), iv('yr1983-yr1984')], robust=True),
  b=[.9038754,-.488049,.2949845,.3628791,-.2508721], se=[.0503179,.1148457,.1418108,.06512,.0713202], cons=(.7433705,.3041672),
  stat=35438.60, j=59, sar=108.43, han=74.22, ar=[-4.52,-.47], diff=[(39,54.86,9,19.36),(13,18.12,35,56.10),(30,42.63,18,31.58),(45,72.84,3,1.38),(46,72.18,2,2.03)])
for nm, wt in (('45','aweight'),('46','pweight')):
    mhb_t(nm, mhb_c(robust=True, weights='obsno', wtype=wt), b=[.8587039,-.5444399,.3739924,.2857002,-.1369853],
      se=[.0855372,.164208,.1673532,.0593107,.0695509], cons=(.7286805,.4342515), stat=18625.50, j=32, sar=54.15, han=24.28,
      ar=[-4.29,0.00], diff=[(18,20.09,3,4.19),(16,21.17,5,3.10)])
mhb_t('47', mhb_c(robust=True, weights='one', wtype='fweight'), b=col, se=colse, cons=(.9766383,.4223274), stat=13586.94, j=32, sar=47.45, han=26.31, ar=[-4.37,-.51], diff=[(18,23.10,3,3.20),(16,21.83,5,4.48)])
mhb_t('50', mhb_c(noleveleq=True, robust=True), b=[.7545189,-.833756,.2921919,.3215694,-.1211999], se=[.0951997,.2406143,.1269805,.1312862,.0731371],
  stat=1107.74, j=28, sar=36.47, han=20.91, ar=[-4.74,-.50], diff=[(13,17.74,5,3.17)])
mhb_t('51', mhb_c(robust=True), spec="n L.n c.w##c.k "+YV, cons=(1.890624,.5597762), stat=7665.41, j=32, sar=91.45, han=33.77, ar=[-2.41,-.68], diff=[(19,32.74,3,1.03),(17,29.58,5,4.20)])
for nm, v in (('52A','i.year'),('52B','yr*')):
    mhb_t(nm, dict(gmmstyle=[mhb_g(collapse=True)], ivstyle=[iv(v)], robust=True), spec="n L.n L(0/1).(w k) "+v,
      b=[.9152722,-.5759085,.2855847,.3341828,-.1884222], se=[.0696053,.132582,.1557351,.06573,.0865037], cons=(1.026417,.4651698),
      stat=13651.48, j=34, sar=47.68, han=26.74, ar=[-4.33,-.53], diff=[(18,23.44,3,3.31),(14,17.41,7,9.33)])
mhb_t('54', mhb_c(robust=True, twostep=True, small=True), b=[.9543012,-.4529306,.1728386,.3139652,-.1788395],
  se=[.0835508,.1222005,.0992884,.0662381,.0883986], cons=(.9691024,.371053), stat=1169.52, j=32, sar=47.45, han=26.31, ar=[-3.24,-.59], diff=[(18,23.10,3,3.20),(16,21.83,5,4.48)])
mhb_wkn = lambda **k: gmm("L.(w k n)", **k)
mhb_t('56', dict(gmmstyle=[mhb_wkn(collapse=True)], ivstyle=[mhb_i(equation='level')], h=2, robust=True, twostep=True),
  b=[.9260351,-.6251556,.378004,.4744677,-.358301], se=[.068557,.1942588,.1710295,.1449782,.1639083], cons=(.8833965,.3607757),
  stat=27713.70, j=30, sar=29.36, han=21.50, ar=[-4.61,-.25], diff=[(16,20.47,3,1.03),(14,17.55,5,3.95)])
mhb_t('57', dict(gmmstyle=[mhb_wkn(laglimits=(1,1))], ivstyle=[mhb_i(equation='level')], h=2, robust=True, twostep=True),
  b=[.9303968,-.6611406,.415362,.5287861,-.4471668], se=[.0414578,.1755743,.1405068,.127796,.1336349], cons=(.8613187,.3563078),
  stat=41848.98, j=48, sar=74.56, han=52.76, ar=[-5.27,-.29], diff=[(16,27.85,21,24.90),(32,45.66,5,7.09)])
mhb_t('58', dict(gmmstyle=[mhb_wkn(laglimits=(1,1), orthogonal=True)], ivstyle=[iv('yr1979-yr1984')], h=2, robust=True, twostep=True, orthogonal=True, noleveleq=True),
  spec="n L.n L(0/1).(w k) yr1979-yr1984", b=[.1564903,-.5348115,.2657853,.6726291,-.2692223], se=[.3661543,.4648164,.423266,.2353476,.1887313],
  stat=549.98, j=24, sar=7.72, han=13.15, ar=[-.79,-1.14], diff=[(7,8.92,6,4.23)])
# commands requested in the previous turn
g3 = dict(gmmstyle=[gmm('L.(n w k)')], ivstyle=[iv('yr*')])
mhb_t('R1', dict(gmmstyle=[gmm('L.(n w k)')], ivstyle=[iv('yr*', equation='level')], h=2, robust=True, twostep=True, small=True), spec="n L.n L(0/1).(w k) yr*",
  b=[.872881,-.7797449,.5268032,.4700773,-.3576081], se=[.0457562,.1177753,.1637725,.0806917,.0808649], cons=(.9637684,.3721802),
  stat=2496.76, j=113, sar=157.41, han=111.59, ar=[-5.81,-.15], diff=[(79,88.15,21,23.43),(93,109.91,7,1.68)])
R2NL = ['L.n','w','k']
mhb_t('R2', dict(gmmstyle=[gmm('L.(n w k)', collapse=True)], ivstyle=[iv('yr*')], orthogonal=True, robust=True, twostep=True), spec="n L.n w k yr1977 yr1978 yr1980-yr1984",
  b=[.9294085,-.3662427,.1404616], se=[.0980908,.1500035,.0642449], cons=(1.264456,.4902872), stat=9980.10, j=32, sar=40.14, han=31.33, ar=[-2.59,-1.03], diff=[(18,30.15,3,1.18),(14,20.31,7,11.02)])
mhb_t('R3', dict(**g3, cluster='ind', twostep=True, small=True), spec="n L.n w k yr*",
  b=[-1.563208,1.064319,1.573495], se=[2.077044,1.034998,2.113275], stat=782.95, j=113, sar=235.07, han=0.0, ar=[.29,-.76], diff=[(83,0,19,0),(97,0,5,0)])
mhb_t('R4', dict(**g3, pca=True, robust=True), spec="n L.n w k yr*",
  b=[.8919971,-.2430226,.141683], se=[.0973208,.1698074,.0588057], cons=(.8624236,.4674887), stat=19959.82, j=30, sar=66.79, han=37.24, ar=[-2.59,-.82], diff=[])
# extra Stata runs (matafavor speed): multiway cluster, arlevels, pca twostep
mhb_t('R5', dict(gmmstyle=[gmm('L.(n w k)', collapse=True)], ivstyle=[iv('yr*')], cluster='id year', twostep=True, small=True), spec="n L.n w k yr*",
  b=[0,.4314067,.4786314], se=[0,.0494441,.4455895], cons=(0,0), stat=1270.41, j=32, sar=49.54, han=0.0, ar=[-2.38,-1.71], diff=[])
mhb_t('R6', dict(**g3, arlevels=True), spec="n L.n w k yr*", b=[.8911271,-.3047374,.1131491], se=[.0197354,.0491743,.013209],
  cons=(1.044061,.1555705), stat=106203.50, j=113, sar=235.07, ar=[6.39,8.73], diff=[(81,132.24,21,102.82),(95,224.68,7,10.38)])
mhb_t('R7', dict(**g3, pca=True, twostep=True, robust=True), spec="n L.n w k yr*", b=[.8561041,-.115763,.1578748], se=[.0931445,.1592592,.0664244],
  cons=(.5006372,.4822345), stat=17347.16, j=30, sar=66.79, han=37.24, ar=[-2.28,-.68], diff=[])
# Roodman (2009) examples, values from current Stata xtabond2
A = dict(gmmstyle=[gmm('L.(n w k)')])
mhb_t('P1', dict(**A, ivstyle=[iv('L(0/2).ys yr*')], noleveleq=True, robust=True, small=True), spec="n L.n L2.n w L.w L(0/2).(k ys) yr*",
  stat=90.98, j=90, sar=120.62, han=73.72, ar=[-5.39,-.78])
mhb_t('P2', dict(**A, ivstyle=[iv('yr*', equation='level')], robust=True, small=True), spec="n L.n L(0/1).(w k) yr*",
  b=[.9356053,-.6309761,.4826203,.4839299,-.4243928], se=[.026569,.1192843,.1383143,.0544281,.059088], cons=(.5425817,.1961218),
  stat=6359.46, j=113, sar=157.54, han=110.70, ar=[-5.46,-.25])
