# Index of exact checks for rank eight

For the constructions, use the [verification of all seven subfactors](https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/main/manuscripts/revised/rank8-subfactors/verification/README.md). Use the [even-part tests](../evenparts/README.md) for the comparison with the eight rings, the multiplicities from the graphs and the two reductions in the common center. The original subfactor programs below remain available as separate checks.

Each row links to the calculation and its output in the full [transcript](expected.txt).
The last column links to selected companion files, including shared inputs and source code.
The [guide](../README.md) describes the calculations and software requirements.

From the extracted directory, use `python3 -B checks/replay.py inventory pueight`
to verify the catalogue and the three moving pairs at discriminant eight.
Use the names in the first column to select other calculations.
The [selective driver](replay.py) includes the shared preliminary output of
`goldenframes` for `goldenproduct` and of `goldenwindow` for `goldenfivebound` and `goldenplain`.
Some checks also run earlier constructions on which they depend.
For the 582 calculations in the following table, use `python3 -B checks/run.py`.
To release memory between groups, use `python3 -B checks/replay.py --batch all`.
Use `--batch all --list` to see the groups, or `--batch 1` to run just the first one.

For the role of each test see [Chapter XXXVII](https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/main/manuscripts/revised/rank8.pdf#page=2156) of the manuscript, starting on page 2156. The [proof index](../PROOFS.md) identifies the classification argument and the realization of each ring.

| Calculation | Transcript lines | Companion files |
| --- | --- | --- |
| [seven](seven.py) | [1–2](expected.txt#L1-L2) |  |
| [sixteen](sixteen.py) | [3–4](expected.txt#L3-L4) |  |
| [five](five.py) | [5–6](expected.txt#L5-L6) |  |
| [centers](centers.py) | [7–15](expected.txt#L7-L15) |  |
| [pell](pell.py) | [16–23](expected.txt#L16-L23) |  |
| [gram](gram.py) | [24–25](expected.txt#L24-L25) |  |
| [cubic](cubic.py) | [26–37](expected.txt#L26-L37) |  |
| [quartic](quartic.py) | [38–51](expected.txt#L38-L51) |  |
| [integral](integral.py) | [52–59](expected.txt#L52-L59) |  |
| [oneorbit](oneorbit.py) | [60–71](expected.txt#L60-L71) |  |
| [manyorbits](manyorbits.py) | [72–84](expected.txt#L72-L84) |  |
| [oddcubic](oddcubic.py) | [85–90](expected.txt#L85-L90) |  |
| [oddsextic](oddsextic.py) | [91–93](expected.txt#L91-L93) |  |
| [oddquartic](oddquartic.py) | [94–99](expected.txt#L94-L99) |  |
| [octic](octic.py) | [100–151](expected.txt#L100-L151) |  |
| [octic_rays](octic_rays.py) | [152–203](expected.txt#L152-L203) |  |
| [quintic](quintic.py) | [204–205](expected.txt#L204-L205) |  |
| [sextic](sextic.py) | [206–309](expected.txt#L206-L309) |  |
| [sextic_units](sextic_units.py) | [310](expected.txt#L310) |  |
| [sextic_rays](sextic_rays.py) | [311–319](expected.txt#L311-L319) |  |
| [ncimag](ncimag.py) | [320–321](expected.txt#L320-L321) |  |
| [ncfour](ncfour.py) | [322–323](expected.txt#L322-L323) |  |
| [ncstatic](ncstatic.py) | [324–326](expected.txt#L324-L326) |  |
| [ncplanes](ncplanes.py) | [327–333](expected.txt#L327-L333) |  |
| [ncmoving](ncmoving.py) | [334–342](expected.txt#L334-L342) |  |
| [psecond](psecond.py) | [343–353](expected.txt#L343-L353) |  |
| [twoeight](twoeight.py) | [354–359](expected.txt#L354-L359) |  |
| [twozero](twozero.py) | [360–365](expected.txt#L360-L365) |  |
| [twosign](twosign.py) | [366–368](expected.txt#L366-L368) |  |
| [twoforms](twoforms.py) | [369–374](expected.txt#L369-L374) |  |
| [twoextra](twoextra.py) | [375–381](expected.txt#L375-L381) |  |
| [tworanges](tworanges.py) | [382–385](expected.txt#L382-L385) |  |
| [twostatic](twostatic.py) | [386–401](expected.txt#L386-L401) |  |
| [twomove](twomove.py) | [402–407](expected.txt#L402-L407) |  |
| [threecubic](threecubic.py) | [408](expected.txt#L408) |  |
| [threestatic](threestatic.py) | [409–413](expected.txt#L409-L413) |  |
| [trifour](trifour.py) | [414–416](expected.txt#L414-L416) |  |
| [trilocal](trilocal.py) | [417–424](expected.txt#L417-L424) |  |
| [tridescent](tridescent.py) | [425](expected.txt#L425) |  |
| [tritails](tritails.py) | [426–427](expected.txt#L426-L427) |  |
| [triplane](triplane.py) | [428–433](expected.txt#L428-L433) |  |
| [trimove](trimove.py) | [434–435](expected.txt#L434-L435) |  |
| [tritwo](tritwo.py) | [436–440](expected.txt#L436-L440) |  |
| [tristhree](tristhree.py) | [441](expected.txt#L441) |  |
| [tritwelve](tritwelve.py) | [442–445](expected.txt#L442-L445) |  |
| [trizero](trizero.py) | [446–447](expected.txt#L446-L447) |  |
| [trizstatic](trizstatic.py) | [448–458](expected.txt#L448-L458) |  |
| [trizmove](trizmove.py) | [459–463](expected.txt#L459-L463) |  |
| [freefour](freefour.py) | [464–473](expected.txt#L464-L473) |  |
| [freeminus](freeminus.py) | [474–478](expected.txt#L474-L478) |  |
| [freedescent](freedescent.py) | [479–481](expected.txt#L479-L481) |  |
| [freetail](freetail.py) | [482](expected.txt#L482) |  |
| [freefive](freefive.py) | [483](expected.txt#L483) |  |
| [freeqd](freeqd.py) | [484](expected.txt#L484) |  |
| [freeqa](freeqa.py) | [485–501](expected.txt#L485-L501) |  |
| [freeqm](freeqm.py) | [502–508](expected.txt#L502-L508) |  |
| [fibquad](fibquad.py) | [509–513](expected.txt#L509-L513) |  |
| [fiboct](fiboct.py) | [514–517](expected.txt#L514-L517) |  |
| [fibdual](fibdual.py) | [518–520](expected.txt#L518-L520) |  |
| [fibequal](fibequal.py) | [521–522](expected.txt#L521-L522) |  |
| [fibstatic](fibstatic.py) | [523–527](expected.txt#L523-L527) |  |
| [inventory](inventory.py) | [528–530](expected.txt#L528-L530) | [inventory.gp](inventory.gp) |
| [fibmoving](fibmoving.py) | [531](expected.txt#L531) |  |
| [fibcross](fibcross.py) | [532–533](expected.txt#L532-L533) | [fibcross.json](fibcross.json) |
| [fibheight](fibheight.py) | [534](expected.txt#L534) |  |
| [fibunits](fibunits.py) | [535–536](expected.txt#L535-L536) |  |
| [freestatic](freestatic.py) | [537–538](expected.txt#L537-L538) |  |
| [paulires](paulires.py) | [539–547](expected.txt#L539-L547) |  |
| [golden](golden.py) | [548–556](expected.txt#L548-L556) |  |
| [lowmass](lowmass.py) | [557–559](expected.txt#L557-L559) |  |
| [fourblocks](fourblocks.py) | [560–578](expected.txt#L560-L578) |  |
| [threecolumn](threecolumn.py) | [579–580](expected.txt#L579-L580) |  |
| [threefixed](threefixed.py) | [581–585](expected.txt#L581-L585) |  |
| [highpu](highpu.py) | [586–596](expected.txt#L586-L596) |  |
| [twelvebound](twelvebound.py) | [597–600](expected.txt#L597-L600) |  |
| [signedfour](signedfour.py) | [601–604](expected.txt#L601-L604) |  |
| [signedfive](signedfive.py) | [605–613](expected.txt#L605-L613) |  |
| [signedtwelve](signedtwelve.py) | [614–632](expected.txt#L614-L632) |  |
| [goldgap](goldgap.py) | [633–636](expected.txt#L633-L636) |  |
| [silvergap](silvergap.py) | [637–639](expected.txt#L637-L639) |  |
| [silverfour](silverfour.py) | [640](expected.txt#L640) |  |
| [silverblocks](silverblocks.py) | [641–654](expected.txt#L641-L654) |  |
| [silverstatic](silverstatic.py) | [655–656](expected.txt#L655-L656) |  |
| [silvermoving](silvermoving.py) | [657–658](expected.txt#L657-L658) |  |
| [silvercolumns](silvercolumns.py) | [659](expected.txt#L659) |  |
| [silverpower](silverpower.py) | [660](expected.txt#L660) |  |
| [goldtails](goldtails.py) | [661–664](expected.txt#L661-L664) |  |
| [goldfixed](goldfixed.py) | [665–666](expected.txt#L665-L666) |  |
| [goldmoving](goldmoving.py) | [667–678](expected.txt#L667-L678) |  |
| [goldstatic](goldstatic.py) | [679–681](expected.txt#L679-L681) |  |
| [goldcolumns](goldcolumns.py) | [682–685](expected.txt#L682-L685) |  |
| [cubichigh](cubichigh.py) | [686–688](expected.txt#L686-L688) |  |
| [cubicsmall](cubicsmall.py) | [689–712](expected.txt#L689-L712) |  |
| [cubicsigns](cubicsigns.py) | [713–718](expected.txt#L713-L718) |  |
| [cubiccenter](cubiccenter.py) | [719–721](expected.txt#L719-L721) |  |
| [cubicdata](cubicdata.py) | [722–723](expected.txt#L722-L723) |  |
| [cubictails](cubictails.py) | [724–729](expected.txt#L724-L729) |  |
| [cubicdouble](cubicdouble.py) | [730–741](expected.txt#L730-L741) |  |
| [cubicintrinsic](cubicintrinsic.py) | [742](expected.txt#L742) |  |
| [cubicdescent](cubicdescent.py) | [743–778](expected.txt#L743-L778) |  |
| [cubiclarge](cubiclarge.py) | [779–786](expected.txt#L779-L786) |  |
| [cubiccolumns](cubiccolumns.py) | [787–788](expected.txt#L787-L788) |  |
| [cubicordinary](cubicordinary.py) | [789–790](expected.txt#L789-L790) |  |
| [cubicend](cubicend.py) | [791–792](expected.txt#L791-L792) |  |
| [octthird](octthird.py) | [793–812](expected.txt#L793-L812) |  |
| [sixirr](sixirr.py) | [813–818](expected.txt#L813-L818) |  |
| [sixrat](sixrat.py) | [819–830](expected.txt#L819-L830) |  |
| [sixpositive](sixpositive.py) | [831–850](expected.txt#L831-L850) |  |
| [sixsmall](sixsmall.py) | [851–858](expected.txt#L851-L858) |  |
| [sixlogs](sixlogs.py) | [859–863](expected.txt#L859-L863) |  |
| [six59](six59.py) | [864–865](expected.txt#L864-L865) |  |
| [sixmode](sixmode.py) | [866](expected.txt#L866) |  |
| [six21](six21.py) | [867–868](expected.txt#L867-L868) |  |
| [sixthirdfree](sixthirdfree.py) | [869](expected.txt#L869) |  |
| [sixdygrid](sixdygrid.py) | [870–873](expected.txt#L870-L873) |  |
| [sixjoint](sixjoint.py) | [874–884](expected.txt#L874-L884) |  |
| [octenergy](octenergy.py) | [885–889](expected.txt#L885-L889) |  |
| [b27](b27.py) | [890–892](expected.txt#L890-L892) | [b27.gp](b27.gp) |
| [qdata](qdata.py) | [893–894](expected.txt#L893-L894) | [qdata.gp](qdata.gp) |
| [qmodules](qmodules.py) | [895–901](expected.txt#L895-L901) |  |
| [rotdata](rotdata.py) | [902–903](expected.txt#L902-L903) | [rotdata.gp](rotdata.gp) |
| [sphgold](sphgold.py) | [904–906](expected.txt#L904-L906) |  |
| [pueight](pueight.py) | [907–918](expected.txt#L907-L918) |  |
| [pularge](pularge.py) | [919–924](expected.txt#L919-L924) |  |
| [pumoving](pumoving.py) | [925–927](expected.txt#L925-L927) |  |
| [pufinal](pufinal.py) | [928–944](expected.txt#L928-L944) |  |
| [puseparated](puseparated.py) | [945–953](expected.txt#L945-L953) |  |
| [pucommon](pucommon.py) | [954–979](expected.txt#L954-L979) |  |
| [puhigh](puhigh.py) | [980–994](expected.txt#L980-L994) |  |
| [pufinite](pufinite.py) | [995–999](expected.txt#L995-L999) |  |
| [pumidmove](pumidmove.py) | [1000–1011](expected.txt#L1000-L1011) |  |
| [pumidsymbol](pumidsymbol.py) | [1012–1021](expected.txt#L1012-L1021) |  |
| [pumidfinite](pumidfinite.py) | [1022–1028](expected.txt#L1022-L1028) |  |
| [thirteendata](thirteendata.py) | [1029–1032](expected.txt#L1029-L1032) | [thirteendata.gp](thirteendata.gp) |
| [q4](q4.py) | [1033–1038](expected.txt#L1033-L1038) | [q4.gp](q4.gp) · [q4tube.gp](q4tube.gp) · [q2.gp](q2.gp) · [q17.gp](q17.gp) |
| [pudozen](pudozen.py) | [1039–1051](expected.txt#L1039-L1051) |  |
| [pudozenstatic](pudozenstatic.py) | [1052–1063](expected.txt#L1052-L1063) |  |
| [pusilverstatic](pusilverstatic.py) | [1064–1075](expected.txt#L1064-L1075) |  |
| [pusilverlong](pusilverlong.py) | [1076–1084](expected.txt#L1076-L1084) |  |
| [pusilverbound](pusilverbound.py) | [1085–1090](expected.txt#L1085-L1090) |  |
| [pusilverend](pusilverend.py) | [1091–1110](expected.txt#L1091-L1110) |  |
| [silverpair](silverpair.py) | [1111–1112](expected.txt#L1111-L1112) | [silverpair.gp](silverpair.gp) |
| [silverthird](silverthird.py) | [1113–1116](expected.txt#L1113-L1116) | [silverthird.gp](silverthird.gp) |
| [silverfourth](silverfourth.py) | [1117–1118](expected.txt#L1117-L1118) | [silverfourth.gp](silverfourth.gp) |
| [goldenprefix](goldenprefix.py) | [1119–1120](expected.txt#L1119-L1120) |  |
| [goldenlast](goldenlast.py) | [1121–1125](expected.txt#L1121-L1125) |  |
| [goldenfinite](goldenfinite.py) | [1126–1131](expected.txt#L1126-L1131) |  |
| [goldenhead](goldenhead.py) | [1132–1134](expected.txt#L1132-L1134) |  |
| [goldenframes](goldenframes.py) | [1135–1136](expected.txt#L1135-L1136) |  |
| [goldenproduct](goldenproduct.py) | [1137–1138](expected.txt#L1137-L1138) |  |
| [goldenwindow](goldenwindow.py) | [1139–1143](expected.txt#L1139-L1143) |  |
| [goldenfivebound](goldenfivebound.py) | [1144–1147](expected.txt#L1144-L1147) |  |
| [goldenplain](goldenplain.py) | [1148–1151](expected.txt#L1148-L1151) |  |
| [goldenranges](goldenranges.py) | [1152–1156](expected.txt#L1152-L1156) |  |
| [goldenspectrum](goldenspectrum.py) | [1157–1160](expected.txt#L1157-L1160) |  |
| [goldenend](goldenend.py) | [1161–1172](expected.txt#L1161-L1172) |  |
| [threeexact](threeexact.py) | [1173–1176](expected.txt#L1173-L1176) |  |
| [signedhigh](signedhigh.py) | [1177–1180](expected.txt#L1177-L1180) |  |
| [signedone](signedone.py) | [1181–1183](expected.txt#L1181-L1183) |  |
| [signed12four](signed12four.py) | [1184–1189](expected.txt#L1184-L1189) |  |
| [signed12one](signed12one.py) | [1190–1198](expected.txt#L1190-L1198) |  |
| [signed12tiny](signed12tiny.py) | [1199–1201](expected.txt#L1199-L1201) |  |
| [signed12middle](signed12middle.py) | [1202–1204](expected.txt#L1202-L1204) |  |
| [signed12direct](signed12direct.py) | [1205](expected.txt#L1205) |  |
| [signed12short](signed12short.py) | [1206–1207](expected.txt#L1206-L1207) |  |
| [signed12long](signed12long.py) | [1208–1211](expected.txt#L1208-L1211) |  |
| [signed12end](signed12end.py) | [1212–1214](expected.txt#L1212-L1214) |  |
| [silverfourlow](silverfourlow.py) | [1215–1216](expected.txt#L1215-L1216) |  |
| [silverfourmid](silverfourmid.py) | [1217–1219](expected.txt#L1217-L1219) |  |
| [silverfourlarge](silverfourlarge.py) | [1220–1224](expected.txt#L1220-L1224) |  |
| [silverfourend](silverfourend.py) | [1225–1226](expected.txt#L1225-L1226) |  |
| [silveronelow](silveronelow.py) | [1227–1230](expected.txt#L1227-L1230) |  |
| [silveronelong](silveronelong.py) | [1231–1232](expected.txt#L1231-L1232) |  |
| [silverone](silverone.py) | [1233–1243](expected.txt#L1233-L1243) |  |
| [silvertwotiny](silvertwotiny.py) | [1244](expected.txt#L1244) |  |
| [silvertwoend](silvertwoend.py) | [1245–1262](expected.txt#L1245-L1262) |  |
| [silvertwolarge](silvertwolarge.py) | [1263–1264](expected.txt#L1263-L1264) |  |
| [silvertwomid](silvertwomid.py) | [1265–1268](expected.txt#L1265-L1268) |  |
| [silvertwoordinary](silvertwoordinary.py) | [1269](expected.txt#L1269) |  |
| [silvertwoequal](silvertwoequal.py) | [1270–1271](expected.txt#L1270-L1271) |  |
| [silvertwoweight](silvertwoweight.py) | [1272](expected.txt#L1272) |  |
| [silvertwoshort](silvertwoshort.py) | [1273–1274](expected.txt#L1273-L1274) |  |
| [silvertwopos](silvertwopos.py) | [1275–1277](expected.txt#L1275-L1277) |  |
| [silvertworepeat](silvertworepeat.py) | [1278–1279](expected.txt#L1278-L1279) |  |
| [silvertwoprice](silvertwoprice.py) | [1280–1282](expected.txt#L1280-L1282) |  |
| [silvertwostatic](silvertwostatic.py) | [1283–1285](expected.txt#L1283-L1285) |  |
| [silvertwoodd](silvertwoodd.py) | [1286–1287](expected.txt#L1286-L1287) |  |
| [silvertwomass](silvertwomass.py) | [1288](expected.txt#L1288) |  |
| [silvertwogcd](silvertwogcd.py) | [1289–1291](expected.txt#L1289-L1291) |  |
| [silvertwoeights](silvertwoeights.py) | [1292–1294](expected.txt#L1292-L1294) |  |
| [goldsignlow](goldsignlow.py) | [1295–1296](expected.txt#L1295-L1296) |  |
| [goldsignone](goldsignone.py) | [1297–1298](expected.txt#L1297-L1298) |  |
| [goldsignfour](goldsignfour.py) | [1299–1300](expected.txt#L1299-L1300) |  |
| [goldsignfourend](goldsignfourend.py) | [1301–1304](expected.txt#L1301-L1304) |  |
| [goldsigntiny](goldsigntiny.py) | [1305–1306](expected.txt#L1305-L1306) |  |
| [goldsignequal](goldsignequal.py) | [1307–1311](expected.txt#L1307-L1311) |  |
| [goldsignsmall](goldsignsmall.py) | [1312–1320](expected.txt#L1312-L1320) |  |
| [ade](ade.py) | [1321–1325](expected.txt#L1321-L1325) |  |
| [goldsignmid](goldsignmid.py) | [1326–1333](expected.txt#L1326-L1333) |  |
| [goldsignlarge](goldsignlarge.py) | [1334–1336](expected.txt#L1334-L1336) |  |
| [quarticdouble](quarticdouble.py) | [1337–1339](expected.txt#L1337-L1339) |  |
| [quarticpositive](quarticpositive.py) | [1340–1343](expected.txt#L1340-L1343) |  |
| [quarticbound](quarticbound.py) | [1344–1345](expected.txt#L1344-L1345) |  |
| [quarticrecover](quarticrecover.py) | [1346–1348](expected.txt#L1346-L1348) |  |
| [quarticthird](quarticthird.py) | [1349–1351](expected.txt#L1349-L1351) |  |
| [quarticprime](quarticprime.py) | [1352–1356](expected.txt#L1352-L1356) |  |
| [quarticfour](quarticfour.py) | [1357–1363](expected.txt#L1357-L1363) |  |
| [quarticconjugate](quarticconjugate.py) | [1364–1366](expected.txt#L1364-L1366) |  |
| [quarticdyadic](quarticdyadic.py) | [1367–1369](expected.txt#L1367-L1369) |  |
| [quarticsix](quarticsix.py) | [1370](expected.txt#L1370) |  |
| [quarticrat](quarticrat.py) | [1371–1391](expected.txt#L1371-L1391) |  |
| [quarticeightnine](quarticeightnine.py) | [1392–1393](expected.txt#L1392-L1393) |  |
| [quarticthreeeight](quarticthreeeight.py) | [1394–1407](expected.txt#L1394-L1407) |  |
| [quarticequal](quarticequal.py) | [1408–1421](expected.txt#L1408-L1421) |  |
| [quarticlong](quarticlong.py) | [1422–1423](expected.txt#L1422-L1423) |  |
| [quartictwopairs](quartictwopairs.py) | [1424–1426](expected.txt#L1424-L1426) |  |
| [quarticonepair](quarticonepair.py) | [1427–1450](expected.txt#L1427-L1450) |  |
| [quarticrationalend](quarticrationalend.py) | [1451–1464](expected.txt#L1451-L1464) |  |
| [quarticlarger](quarticlarger.py) | [1465–1504](expected.txt#L1465-L1504) |  |
| [quarticbigpole](quarticbigpole.py) | [1505–1506](expected.txt#L1505-L1506) |  |
| [quarticfourbound](quarticfourbound.py) | [1507–1524](expected.txt#L1507-L1524) |  |
| [quarticfifteen](quarticfifteen.py) | [1525–1527](expected.txt#L1525-L1527) |  |
| [quarticfifteencomplex](quarticfifteencomplex.py) | [1528–1541](expected.txt#L1528-L1541) |  |
| [quarticfortybound](quarticfortybound.py) | [1542–1544](expected.txt#L1542-L1544) |  |
| [a1](a1.py) | [1545–1546](expected.txt#L1545-L1546) | [a1.cc](a1.cc) · [a1.txt](a1.txt) |
| [quartictwogenuine](quartictwogenuine.py) | [1547–1549](expected.txt#L1547-L1549) |  |
| [quarticeightsixteen](quarticeightsixteen.py) | [1550–1551](expected.txt#L1550-L1551) |  |
| [quarticotherorbit](quarticotherorbit.py) | [1552–1553](expected.txt#L1552-L1553) |  |
| [a2](a2.py) | [1554–1555](expected.txt#L1554-L1555) | [a2.cc](a2.cc) · [a2.txt](a2.txt) |
| [a3](a3.py) | [1556–1557](expected.txt#L1556-L1557) | [a3.cc](a3.cc) · [a3.txt](a3.txt) |
| [quarticsigned](quarticsigned.py) | [1558](expected.txt#L1558) |  |
| [quarticonegenuine](quarticonegenuine.py) | [1559–1564](expected.txt#L1559-L1564) |  |
| [quarticboth](quarticboth.py) | [1565–1567](expected.txt#L1565-L1567) |  |
| [quarticsignedgrid](quarticsignedgrid.py) | [1568](expected.txt#L1568) |  |
| [a4](a4.py) | [1569–1570](expected.txt#L1569-L1570) | [a4.cc](a4.cc) · [a4.txt](a4.txt) |
| [quarticlargesingle](quarticlargesingle.py) | [1571–1581](expected.txt#L1571-L1581) |  |
| [quarticsmallend](quarticsmallend.py) | [1582–1596](expected.txt#L1582-L1596) |  |
| [oct85](oct85.py) | [1597](expected.txt#L1597) |  |
| [quarticsignedlength](quarticsignedlength.py) | [1598](expected.txt#L1598) |  |
| [quarticsignedratio](quarticsignedratio.py) | [1599](expected.txt#L1599) |  |
| [quarticsignedcycle](quarticsignedcycle.py) | [1600–1601](expected.txt#L1600-L1601) |  |
| [quarticsignedsame](quarticsignedsame.py) | [1602–1613](expected.txt#L1602-L1613) |  |
| [quartictracedual](quartictracedual.py) | [1614–1616](expected.txt#L1614-L1616) |  |
| [oct140base](oct140base.py) | [1617–1620](expected.txt#L1617-L1620) |  |
| [oct140sign](oct140sign.py) | [1621–1623](expected.txt#L1621-L1623) |  |
| [oct48](oct48.py) | [1624–1625](expected.txt#L1624-L1625) | [oct48.cc](oct48.cc) · [oct48.txt](oct48.txt) |
| [quarticsignednorm](quarticsignednorm.py) | [1626–1627](expected.txt#L1626-L1627) |  |
| [quarticsignedheight](quarticsignedheight.py) | [1628–1634](expected.txt#L1628-L1634) |  |
| [quarticsignedrange](quarticsignedrange.py) | [1635–1638](expected.txt#L1635-L1638) |  |
| [quarticmovingratio](quarticmovingratio.py) | [1639–1644](expected.txt#L1639-L1644) |  |
| [quarticsignedescape](quarticsignedescape.py) | [1645](expected.txt#L1645) |  |
| [oct60base](oct60base.py) | [1646–1647](expected.txt#L1646-L1647) | [oct60base.cc](oct60base.cc) · [oct60base.txt](oct60base.txt) |
| [quarticsignedrows](quarticsignedrows.py) | [1648–1649](expected.txt#L1648-L1649) |  |
| [quarticsignedunits](quarticsignedunits.py) | [1650–1654](expected.txt#L1650-L1654) | [quarticsignedunits.cc](quarticsignedunits.cc) |
| [oct60low](oct60low.py) | [1655–1657](expected.txt#L1655-L1657) | [oct60low.cc](oct60low.cc) · [oct60low.txt](oct60low.txt) |
| [quarticsignedgenerator](quarticsignedgenerator.py) | [1658–1660](expected.txt#L1658-L1660) |  |
| [quarticsignedequalnorm](quarticsignedequalnorm.py) | [1661–1676](expected.txt#L1661-L1676) | [quarticsignedequalnorm.json](quarticsignedequalnorm.json) |
| [oct60half](oct60half.py) | [1677–1678](expected.txt#L1677-L1678) | [oct60half.cc](oct60half.cc) · [oct60half.txt](oct60half.txt) |
| [quarticsignedfinite](quarticsignedfinite.py) | [1679–1681](expected.txt#L1679-L1681) |  |
| [quarticsignedfinish](quarticsignedfinish.py) | [1682–1686](expected.txt#L1682-L1686) |  |
| [quarticsignedjoint](quarticsignedjoint.py) | [1687–1723](expected.txt#L1687-L1723) | [quarticsignedjoint.json](quarticsignedjoint.json) |
| [oct60polar](oct60polar.py) | [1724](expected.txt#L1724) |  |
| [quarticsignedspread](quarticsignedspread.py) | [1725](expected.txt#L1725) | [quarticsignedspread.json](quarticsignedspread.json) |
| [quarticsignedmixed](quarticsignedmixed.py) | [1726–1736](expected.txt#L1726-L1736) |  |
| [oct80](oct80.py) | [1737–1775](expected.txt#L1737-L1775) | [oct80.cc](oct80.cc) |
| [quarticsignedbalance](quarticsignedbalance.py) | [1776](expected.txt#L1776) | [quarticsignedbalance.json](quarticsignedbalance.json) |
| [quarticsignedpaired](quarticsignedpaired.py) | [1777–1821](expected.txt#L1777-L1821) | [quarticsignedpaired.json](quarticsignedpaired.json) |
| [quarticplus](quarticplus.py) | [1822–1831](expected.txt#L1822-L1831) |  |
| [quarticlowerdegree](quarticlowerdegree.py) | [1832–1848](expected.txt#L1832-L1848) |  |
| [quarticsignedbounded](quarticsignedbounded.py) | [1849–1855](expected.txt#L1849-L1855) |  |
| [oct60axis](oct60axis.py) | [1856](expected.txt#L1856) | [oct60axis.txt](oct60axis.txt) |
| [oct60three](oct60three.py) | [1857–1859](expected.txt#L1857-L1859) |  |
| [quarticsignedupper](quarticsignedupper.py) | [1860–1864](expected.txt#L1860-L1864) |  |
| [quarticboundedunits](quarticboundedunits.py) | [1865–1879](expected.txt#L1865-L1879) |  |
| [quarticfar](quarticfar.py) | [1880–1881](expected.txt#L1880-L1881) |  |
| [oct60gram](oct60gram.py) | [1882–1883](expected.txt#L1882-L1883) | [oct60gram.cc](oct60gram.cc) · [oct60gram.txt](oct60gram.txt) |
| [oct105165](oct105165.py) | [1884–1893](expected.txt#L1884-L1893) | [oct105165.cc](oct105165.cc) |
| [quarticordinarylarge](quarticordinarylarge.py) | [1894](expected.txt#L1894) | [quarticordinarylarge.json](quarticordinarylarge.json) |
| [quarticfarpair](quarticfarpair.py) | [1895](expected.txt#L1895) |  |
| [quarticfarplaces](quarticfarplaces.py) | [1896](expected.txt#L1896) |  |
| [quartictransitive](quartictransitive.py) | [1897–1899](expected.txt#L1897-L1899) | [quartictransitive.json](quartictransitive.json) |
| [octpair120](octpair120.py) | [1900–1920](expected.txt#L1900-L1920) | [octpair120.cc](octpair120.cc) · [octpair120.txt](octpair120.txt) |
| [quarticlong60](quarticlong60.py) | [1921](expected.txt#L1921) | [quarticlong60.json](quarticlong60.json) |
| [quarticgeneratorlarge](quarticgeneratorlarge.py) | [1922–1923](expected.txt#L1922-L1923) |  |
| [quarticlong85](quarticlong85.py) | [1924](expected.txt#L1924) | [quarticlong85.json](quarticlong85.json) |
| [quarticinvolutionfixed](quarticinvolutionfixed.py) | [1925–1930](expected.txt#L1925-L1930) |  |
| [quarticinvolutionfar](quarticinvolutionfar.py) | [1931–1935](expected.txt#L1931-L1935) |  |
| [quarticinvolutionfarther](quarticinvolutionfarther.py) | [1936](expected.txt#L1936) | [quarticinvolutionfarther.json](quarticinvolutionfarther.json) |
| [quarticgeneratorunits](quarticgeneratorunits.py) | [1937–1940](expected.txt#L1937-L1940) | [quarticgeneratorunits.cc](quarticgeneratorunits.cc) |
| [quarticlongresidue](quarticlongresidue.py) | [1941](expected.txt#L1941) | [quarticlongresidue.json](quarticlongresidue.json) |
| [quarticinvolutionheight](quarticinvolutionheight.py) | [1942–1955](expected.txt#L1942-L1955) | [quarticinvolutionheight.cc](quarticinvolutionheight.cc) |
| [quarticinvolutionratios](quarticinvolutionratios.py) | [1956–1966](expected.txt#L1956-L1966) |  |
| [quarticlongordinary](quarticlongordinary.py) | [1967–1970](expected.txt#L1967-L1970) | [quarticlongordinary.json](quarticlongordinary.json) |
| [octmultibase](octmultibase.py) | [1971–1979](expected.txt#L1971-L1979) | [octmultibase.cc](octmultibase.cc) |
| [quarticlongfour](quarticlongfour.py) | [1980](expected.txt#L1980) | [quarticlongfour.json](quarticlongfour.json) |
| [quarticlongtwo](quarticlongtwo.py) | [1981](expected.txt#L1981) | [quarticlongtwo.json](quarticlongtwo.json) |
| [quarticlonggrid](quarticlonggrid.py) | [1982](expected.txt#L1982) | [quarticlonggrid.json](quarticlonggrid.json) |
| [quarticlongcross](quarticlongcross.py) | [1983](expected.txt#L1983) | [quarticlongcross.json](quarticlongcross.json) |
| [octmultiunits](octmultiunits.py) | [1984–1989](expected.txt#L1984-L1989) | [octmultiunits.cc](octmultiunits.cc) |
| [quarticlongrational](quarticlongrational.py) | [1990](expected.txt#L1990) | [quarticlongrational.json](quarticlongrational.json) |
| [quarticlongsixteen](quarticlongsixteen.py) | [1991](expected.txt#L1991) | [quarticlongsixteen.json](quarticlongsixteen.json) |
| [quarticlongtriple](quarticlongtriple.py) | [1992](expected.txt#L1992) | [quarticlongtriple.json](quarticlongtriple.json) |
| [octmultinext](octmultinext.py) | [1993–1999](expected.txt#L1993-L1999) | [octmultinext.cc](octmultinext.cc) · [octmultinext.txt](octmultinext.txt) |
| [octmultianti](octmultianti.py) | [2000–2004](expected.txt#L2000-L2004) | [octmultianti.cc](octmultianti.cc) |
| [octmultiseven](octmultiseven.py) | [2005–2013](expected.txt#L2005-L2013) | [octmultiseven.cc](octmultiseven.cc) |
| [oct140real](oct140real.py) | [2014–2018](expected.txt#L2014-L2018) |  |
| [octmultisix](octmultisix.py) | [2019–2023](expected.txt#L2019-L2023) | [octmultisix.cc](octmultisix.cc) |
| [oct60gain](oct60gain.py) | [2024–2025](expected.txt#L2024-L2025) | [oct60gain.cc](oct60gain.cc) |
| [oct140seven](oct140seven.py) | [2026–2029](expected.txt#L2026-L2029) |  |
| [octforty](octforty.py) | [2030–2035](expected.txt#L2030-L2035) | [octforty.cc](octforty.cc) · [octforty.hpp](octforty.hpp) |
| [oct60pack](oct60pack.py) | [2036](expected.txt#L2036) | [oct60pack.cc](oct60pack.cc) |
| [octmultisecond](octmultisecond.py) | [2037–2090](expected.txt#L2037-L2090) | [octmultisecond.cc](octmultisecond.cc) |
| [oct40lower](oct40lower.py) | [2091–2105](expected.txt#L2091-L2105) | [oct40lower.cc](oct40lower.cc) · [oct40lower.hpp](oct40lower.hpp) · [oct40lower.txt](oct40lower.txt) |
| [oct40local](oct40local.py) | [2106–2113](expected.txt#L2106-L2113) | [oct40local.cc](oct40local.cc) |
| [oct40angles](oct40angles.py) | [2114](expected.txt#L2114) |  |
| [oct40two](oct40two.py) | [2115](expected.txt#L2115) |  |
| [oct40frames](oct40frames.py) | [2116–2130](expected.txt#L2116-L2130) | [oct40frames.cc](oct40frames.cc) |
| [oct40joint](oct40joint.py) | [2131–2137](expected.txt#L2131-L2137) | [oct40joint.cc](oct40joint.cc) |
| [oct60cross](oct60cross.py) | [2138](expected.txt#L2138) | [oct60cross.cc](oct60cross.cc) · [oct60cross.txt](oct60cross.txt) |
| [oct60moments](oct60moments.py) | [2139](expected.txt#L2139) | [oct60moments.cc](oct60moments.cc) · [oct60moments.txt](oct60moments.txt) |
| [oct60fixed](oct60fixed.py) | [2140–2141](expected.txt#L2140-L2141) | [oct60fixed.cc](oct60fixed.cc) |
| [oct60pairs](oct60pairs.py) | [2142](expected.txt#L2142) | [oct60pairs.cc](oct60pairs.cc) |
| [oct60sixend](oct60sixend.py) | [2143](expected.txt#L2143) | [oct60sixend.cc](oct60sixend.cc) |
| [oct60seven](oct60seven.py) | [2144](expected.txt#L2144) | [oct60seven.cc](oct60seven.cc) |
| [octmultiunittrace](octmultiunittrace.py) | [2145](expected.txt#L2145) | [octmultiunittrace.cc](octmultiunittrace.cc) |
| [oct60root](oct60root.py) | [2146](expected.txt#L2146) | [oct60root.cc](oct60root.cc) |
| [oct60nonzero](oct60nonzero.py) | [2147](expected.txt#L2147) | [oct60nonzero.cc](oct60nonzero.cc) |
| [octmultitop](octmultitop.py) | [2148](expected.txt#L2148) | [octmultitop.cc](octmultitop.cc) · [octmultitop.txt](octmultitop.txt) |
| [octmultispectral](octmultispectral.py) | [2149](expected.txt#L2149) | [octmultispectral.cc](octmultispectral.cc) · [octmultispectral.txt](octmultispectral.txt) |
| [oct60angle](oct60angle.py) | [2150](expected.txt#L2150) | [oct60angle.cc](oct60angle.cc) |
| [oct60regular](oct60regular.py) | [2151](expected.txt#L2151) | [oct60regular.cc](oct60regular.cc) |
| [oct60wide](oct60wide.py) | [2152](expected.txt#L2152) | [oct60wide.cc](oct60wide.cc) |
| [oct60res](oct60res.py) | [2153](expected.txt#L2153) | [oct60res.cc](oct60res.cc) |
| [octmultifour](octmultifour.py) | [2154](expected.txt#L2154) | [octmultifour.cc](octmultifour.cc) · [octmultifour.txt](octmultifour.txt) |
| [octmultifivecase](octmultifivecase.py) | [2155](expected.txt#L2155) | [octmultifivecase.cc](octmultifivecase.cc) · [octmultifivecase.txt](octmultifivecase.txt) |
| [octmultislope](octmultislope.py) | [2156](expected.txt#L2156) | [octmultislope.cc](octmultislope.cc) |
| [octmultishift](octmultishift.py) | [2157](expected.txt#L2157) | [octmultishift.cc](octmultishift.cc) |
| [oct60quint](oct60quint.py) | [2158](expected.txt#L2158) | [oct60quint.cc](oct60quint.cc) · [oct60quint.txt](oct60quint.txt) |
| [oct60span](oct60span.py) | [2159](expected.txt#L2159) | [oct60span.cc](oct60span.cc) |
| [octmultipair](octmultipair.py) | [2160](expected.txt#L2160) | [octmultipair.cc](octmultipair.cc) |
| [oct60energy](oct60energy.py) | [2161](expected.txt#L2161) | [oct60energy.cc](oct60energy.cc) · [oct60energy.txt](oct60energy.txt) |
| [oct60top](oct60top.py) | [2162](expected.txt#L2162) | [oct60top.cc](oct60top.cc) |
| [oct60separate](oct60separate.py) | [2163](expected.txt#L2163) | [oct60separate.cc](oct60separate.cc) |
| [oct60eighth](oct60eighth.py) | [2164](expected.txt#L2164) | [oct60eighth.cc](oct60eighth.cc) |
| [octmultifiveplus](octmultifiveplus.py) | [2165](expected.txt#L2165) | [octmultifiveplus.cc](octmultifiveplus.cc) |
| [oct60direction](oct60direction.py) | [2166](expected.txt#L2166) | [oct60direction.cc](oct60direction.cc) |
| [octmulticross](octmulticross.py) | [2167](expected.txt#L2167) | [octmulticross.cc](octmulticross.cc) |
| [octmultisignpair](octmultisignpair.py) | [2168](expected.txt#L2168) | [octmultisignpair.cc](octmultisignpair.cc) |
| [oct60contact](oct60contact.py) | [2169](expected.txt#L2169) | [oct60contact.cc](oct60contact.cc) |
| [oct60miss](oct60miss.py) | [2170](expected.txt#L2170) | [oct60miss.cc](oct60miss.cc) |
| [oct60twosupport](oct60twosupport.py) | [2171](expected.txt#L2171) | [oct60twosupport.cc](oct60twosupport.cc) |
| [oct60twobound](oct60twobound.py) | [2172](expected.txt#L2172) | [oct60twobound.cc](oct60twobound.cc) |
| [oct60twofive](oct60twofive.py) | [2173](expected.txt#L2173) | [oct60twofive.cc](oct60twofive.cc) |
| [octmultifivepair](octmultifivepair.py) | [2174](expected.txt#L2174) | [octmultifivepair.cc](octmultifivepair.cc) · [octmultifivepair.txt](octmultifivepair.txt) |
| [oct60realpair](oct60realpair.py) | [2175](expected.txt#L2175) | [oct60realpair.cc](oct60realpair.cc) |
| [oct60squaremix](oct60squaremix.py) | [2176](expected.txt#L2176) | [oct60squaremix.cc](oct60squaremix.cc) |
| [octmultifivecontact](octmultifivecontact.py) | [2177](expected.txt#L2177) | [octmultifivecontact.cc](octmultifivecontact.cc) · [octmultifivecontact.txt](octmultifivecontact.txt) |
| [octmultiparity](octmultiparity.py) | [2178](expected.txt#L2178) | [octmultiparity.cc](octmultiparity.cc) |
| [octmultigamma](octmultigamma.py) | [2179](expected.txt#L2179) | [octmultigamma.cc](octmultigamma.cc) |
| [oct60fiveorbit](oct60fiveorbit.py) | [2180](expected.txt#L2180) | [oct60fiveorbit.cc](oct60fiveorbit.cc) |
| [oct60positive](oct60positive.py) | [2181](expected.txt#L2181) | [oct60positive.cc](oct60positive.cc) |
| [oct60pairedcost](oct60pairedcost.py) | [2182](expected.txt#L2182) | [oct60pairedcost.cc](oct60pairedcost.cc) |
| [octmultirows](octmultirows.py) | [2183](expected.txt#L2183) | [octmultirows.cc](octmultirows.cc) |
| [oct60tilt](oct60tilt.py) | [2184](expected.txt#L2184) | [oct60tilt.cc](oct60tilt.cc) · [oct60tilt.txt](oct60tilt.txt) |
| [octmultiangles](octmultiangles.py) | [2185](expected.txt#L2185) | [octmultiangles.txt](octmultiangles.txt) |
| [oct60absorb](oct60absorb.py) | [2186](expected.txt#L2186) | [oct60absorb.cc](oct60absorb.cc) · [oct60absorb.txt](oct60absorb.txt) |
| [oct60quarter](oct60quarter.py) | [2187](expected.txt#L2187) | [oct60quarter.cc](oct60quarter.cc) |
| [octmultigrid](octmultigrid.py) | [2188](expected.txt#L2188) | [octmultigrid.cc](octmultigrid.cc) |
| [oct60shared](oct60shared.py) | [2189](expected.txt#L2189) | [oct60shared.cc](oct60shared.cc) · [oct60shared.txt](oct60shared.txt) |
| [octmultipositive](octmultipositive.py) | [2190](expected.txt#L2190) | [octmultipositive.cc](octmultipositive.cc) |
| [oct60fifthcontact](oct60fifthcontact.py) | [2191](expected.txt#L2191) | [oct60fifthcontact.cc](oct60fifthcontact.cc) |
| [oct60fourth](oct60fourth.py) | [2192](expected.txt#L2192) | [oct60fourth.cc](oct60fourth.cc) |
| [octmultifiveodd](octmultifiveodd.py) | [2193](expected.txt#L2193) | [octmultifiveodd.cc](octmultifiveodd.cc) · [octmultifiveodd.txt](octmultifiveodd.txt) |
| [octmultifivephase](octmultifivephase.py) | [2194](expected.txt#L2194) | [octmultifivephase.cc](octmultifivephase.cc) |
| [octmultifiveblocks](octmultifiveblocks.py) | [2195](expected.txt#L2195) | [octmultifiveblocks.cc](octmultifiveblocks.cc) |
| [octmultihigh](octmultihigh.py) | [2196](expected.txt#L2196) | [octmultihigh.cc](octmultihigh.cc) · [octmultihigh.txt](octmultihigh.txt) |
| [oct60fourphase](oct60fourphase.py) | [2197](expected.txt#L2197) | [oct60fourphase.cc](oct60fourphase.cc) |
| [oct60sixnorm](oct60sixnorm.py) | [2198](expected.txt#L2198) | [oct60sixnorm.cc](oct60sixnorm.cc) |
| [octmulticommon](octmulticommon.py) | [2199](expected.txt#L2199) | [octmulticommon.cc](octmulticommon.cc) |
| [oct60secondpair](oct60secondpair.py) | [2200](expected.txt#L2200) | [oct60secondpair.cc](oct60secondpair.cc) |
| [oct60period](oct60period.py) | [2201](expected.txt#L2201) | [oct60period.cc](oct60period.cc) |
| [octmultinonzero](octmultinonzero.py) | [2202](expected.txt#L2202) | [octmultinonzero.cc](octmultinonzero.cc) |
| [octmultithreeone](octmultithreeone.py) | [2203](expected.txt#L2203) |  |
| [oct60twoangles](oct60twoangles.py) | [2204](expected.txt#L2204) | [oct60twoangles.cc](oct60twoangles.cc) |
| [octmultiallcoeff](octmultiallcoeff.py) | [2205](expected.txt#L2205) |  |
| [oct60dichotomy](oct60dichotomy.py) | [2206](expected.txt#L2206) | [oct60dichotomy.cc](oct60dichotomy.cc) |
| [octmultifiveangular](octmultifiveangular.py) | [2207](expected.txt#L2207) | [octmultifiveangular.cc](octmultifiveangular.cc) |
| [oct60ynorm](oct60ynorm.py) | [2208](expected.txt#L2208) | [oct60ynorm.cc](oct60ynorm.cc) |
| [octmultifiveone](octmultifiveone.py) | [2209](expected.txt#L2209) |  |
| [octmultiupper](octmultiupper.py) | [2210](expected.txt#L2210) | [octmultiupper.cc](octmultiupper.cc) · [octmultiupper.txt](octmultiupper.txt) |
| [octmultinormal](octmultinormal.py) | [2211](expected.txt#L2211) | [octmultinormal.cc](octmultinormal.cc) |
| [oct60contactpair](oct60contactpair.py) | [2212](expected.txt#L2212) | [oct60contactpair.cc](oct60contactpair.cc) |
| [oct60fullorbit](oct60fullorbit.py) | [2213](expected.txt#L2213) | [oct60fullorbit.cc](oct60fullorbit.cc) |
| [octmultilow](octmultilow.py) | [2214](expected.txt#L2214) | [octmultilow.cc](octmultilow.cc) |
| [octmultiwave](octmultiwave.py) | [2215](expected.txt#L2215) | [octmultiwave.cc](octmultiwave.cc) |
| [octmultilight](octmultilight.py) | [2216](expected.txt#L2216) | [octmultilight.cc](octmultilight.cc) · [octmultilight.txt](octmultilight.txt) |
| [oct60transitive](oct60transitive.py) | [2217](expected.txt#L2217) | [oct60transitive.cc](oct60transitive.cc) |
| [octmultisparse](octmultisparse.py) | [2218](expected.txt#L2218) | [octmultisparse.cc](octmultisparse.cc) |
| [octmultifivenorm](octmultifivenorm.py) | [2219](expected.txt#L2219) | [octmultifivenorm.cc](octmultifivenorm.cc) |
| [octmultifivetriple](octmultifivetriple.py) | [2220](expected.txt#L2220) | [octmultifivetriple.cc](octmultifivetriple.cc) |
| [oct60doublebudget](oct60doublebudget.py) | [2221](expected.txt#L2221) | [oct60doublebudget.cc](oct60doublebudget.cc) |
| [octmultiedge](octmultiedge.py) | [2222](expected.txt#L2222) | [octmultiedge.cc](octmultiedge.cc) · [octmultiedge.txt](octmultiedge.txt) |
| [octmultiwavepeak](octmultiwavepeak.py) | [2223](expected.txt#L2223) | [octmultiwavepeak.cc](octmultiwavepeak.cc) |
| [octmultisection](octmultisection.py) | [2224](expected.txt#L2224) | [octmultisection.cc](octmultisection.cc) |
| [oct60contactcost](oct60contactcost.py) | [2225](expected.txt#L2225) | [oct60contactcost.cc](oct60contactcost.cc) |
| [octmultifiveseven](octmultifiveseven.py) | [2226](expected.txt#L2226) | [octmultifiveseven.cc](octmultifiveseven.cc) |
| [octmultilift](octmultilift.py) | [2227](expected.txt#L2227) | [octmultilift.cc](octmultilift.cc) |
| [octmultialone](octmultialone.py) | [2228](expected.txt#L2228) | [octmultialone.cc](octmultialone.cc) · [octmultilossrow.cc](octmultilossrow.cc) |
| [oct60quantum](oct60quantum.py) | [2229](expected.txt#L2229) | [oct60quantum.cc](oct60quantum.cc) |
| [oct60halfstep](oct60halfstep.py) | [2230](expected.txt#L2230) | [oct60halfstep.cc](oct60halfstep.cc) |
| [octmultiwaverows](octmultiwaverows.py) | [2231](expected.txt#L2231) | [octmultiwaverows.cc](octmultiwaverows.cc) |
| [octmultiwavefull](octmultiwavefull.py) | [2232](expected.txt#L2232) | [octmultiwavefull.cc](octmultiwavefull.cc) |
| [octmultiwaveblock](octmultiwaveblock.py) | [2233](expected.txt#L2233) | [octmultiwaveblock.cc](octmultiwaveblock.cc) |
| [octmultifork](octmultifork.py) | [2234](expected.txt#L2234) | [octmultifork.cc](octmultifork.cc) · [octmultilossrow.cc](octmultilossrow.cc) · [octmultifivepairbound.py](octmultifivepairbound.py) · [octmultiedge.txt](octmultiedge.txt) |
| [octmultiregular](octmultiregular.py) | [2235](expected.txt#L2235) | [octmultiregular.cc](octmultiregular.cc) · [octmultiregular.txt](octmultiregular.txt) |
| [octmultiwaveend](octmultiwaveend.py) | [2236](expected.txt#L2236) | [octmultiwaveend.cc](octmultiwaveend.cc) |
| [oct60imaginary](oct60imaginary.py) | [2237](expected.txt#L2237) | [oct60imaginary.cc](oct60imaginary.cc) |
| [octmultitriple](octmultitriple.py) | [2238](expected.txt#L2238) | [octmultitriple.cc](octmultitriple.cc) · [octmultitriple.txt](octmultitriple.txt) |
| [octmultiextra](octmultiextra.py) | [2239](expected.txt#L2239) | [octmultiextra.cc](octmultiextra.cc) · [octmultiextra.txt](octmultiextra.txt) |
| [oct60twopure](oct60twopure.py) | [2240](expected.txt#L2240) | [oct60twopure.cc](oct60twopure.cc) |
| [octmultishortgroups](octmultishortgroups.py) | [2241](expected.txt#L2241) | [octmultishortgroups.cc](octmultishortgroups.cc) |
| [oct60twotype](oct60twotype.py) | [2242](expected.txt#L2242) | [oct60twotype.cc](oct60twotype.cc) |
| [oct60jointsecond](oct60jointsecond.py) | [2243](expected.txt#L2243) | [oct60jointsecond.cc](oct60jointsecond.cc) |
| [octmultisplit](octmultisplit.py) | [2244](expected.txt#L2244) | [octmultisplit.cc](octmultisplit.cc) |
| [octmultieightgroup](octmultieightgroup.py) | [2245](expected.txt#L2245) | [octmultieightgroup.cc](octmultieightgroup.cc) · [octmultieightgroup.txt](octmultieightgroup.txt) |
| [oct60project](oct60project.py) | [2246](expected.txt#L2246) | [oct60project.cc](oct60project.cc) |
| [octmultifiveequal](octmultifiveequal.py) | [2247](expected.txt#L2247) | [octmultifiveequal.cc](octmultifiveequal.cc) |
| [octmultifiveend](octmultifiveend.py) | [2248](expected.txt#L2248) | [octmultifiveend.cc](octmultifiveend.cc) |
| [octmultimirror](octmultimirror.py) | [2249](expected.txt#L2249) | [octmultimirror.cc](octmultimirror.cc) |
| [octmultimirrorbound](octmultimirrorbound.py) | [2250](expected.txt#L2250) | [octmultimirrorbound.txt](octmultimirrorbound.txt) |
| [octmultieightunit](octmultieightunit.py) | [2251](expected.txt#L2251) | [octmultieightunit.cc](octmultieightunit.cc) |
| [oct60indicator](oct60indicator.py) | [2252](expected.txt#L2252) | [oct60indicator.cc](oct60indicator.cc) |
| [octmultiquarter](octmultiquarter.py) | [2253](expected.txt#L2253) | [octmultiquarter.cc](octmultiquarter.cc) |
| [octmultidual](octmultidual.py) | [2254](expected.txt#L2254) | [octmultidual.cc](octmultidual.cc) |
| [octmulticode](octmulticode.py) | [2255](expected.txt#L2255) | [octmulticode.cc](octmulticode.cc) · [octmulticode.txt](octmulticode.txt) |
| [octmultiquarters](octmultiquarters.py) | [2256](expected.txt#L2256) | [octmultiquarters.cc](octmultiquarters.cc) |
| [octmultieightshort](octmultieightshort.py) | [2257](expected.txt#L2257) | [octmultieightshort.cc](octmultieightshort.cc) |
| [octmultisymmetric](octmultisymmetric.py) | [2258](expected.txt#L2258) | [octmultisymmetric.cc](octmultisymmetric.cc) |
| [octmultihalfpair](octmultihalfpair.py) | [2259](expected.txt#L2259) | [octmultihalfpair.cc](octmultihalfpair.cc) |
| [octmultihalfentry](octmultihalfentry.py) | [2260](expected.txt#L2260) | [octmultihalfentry.cc](octmultihalfentry.cc) |
| [octmultieightthree](octmultieightthree.py) | [2261](expected.txt#L2261) | [octmultieightthree.cc](octmultieightthree.cc) |
| [octmulticlip](octmulticlip.py) | [2262](expected.txt#L2262) | [octmulticlip.cc](octmulticlip.cc) |
| [oct60split](oct60split.py) | [2263](expected.txt#L2263) | [oct60split.cc](oct60split.cc) |
| [octmultieightangle](octmultieightangle.py) | [2264](expected.txt#L2264) | [octmultieightangle.cc](octmultieightangle.cc) |
| [octmultitag](octmultitag.py) | [2265](expected.txt#L2265) | [octmultitag.cc](octmultitag.cc) |
| [octmultiweights](octmultiweights.py) | [2266](expected.txt#L2266) | [octmultiweights.cc](octmultiweights.cc) · [octmultiweights.txt](octmultiweights.txt) |
| [oct60unitary](oct60unitary.py) | [2267](expected.txt#L2267) | [oct60unitary.cc](oct60unitary.cc) |
| [octmultiscale](octmultiscale.py) | [2268](expected.txt#L2268) | [octmultiscale.cc](octmultiscale.cc) · [octmultiscale.txt](octmultiscale.txt) |
| [octmultiunequal](octmultiunequal.py) | [2269](expected.txt#L2269) | [octmultiunequal.cc](octmultiunequal.cc) |
| [octmultiquartersigned](octmultiquartersigned.py) | [2270](expected.txt#L2270) | [octmultiquartersigned.cc](octmultiquartersigned.cc) |
| [octmultihalfjoint](octmultihalfjoint.py) | [2271](expected.txt#L2271) | [octmultihalfjoint.cc](octmultihalfjoint.cc) · [octmultihalfjoint.txt](octmultihalfjoint.txt) |
| [octmultifourmasses](octmultifourmasses.py) | [2272](expected.txt#L2272) |  |
| [octmultieightprime](octmultieightprime.py) | [2273](expected.txt#L2273) | [octmultieightprime.cc](octmultieightprime.cc) |
| [octmultimixed](octmultimixed.py) | [2274](expected.txt#L2274) | [octmultimixed.cc](octmultimixed.cc) |
| [octmultiproper](octmultiproper.py) | [2275](expected.txt#L2275) | [octmultiproper.cc](octmultiproper.cc) · [octmultiproper.txt](octmultiproper.txt) |
| [octmultithreecontact](octmultithreecontact.py) | [2276](expected.txt#L2276) | [octmultithreecontact.cc](octmultithreecontact.cc) |
| [octmultieightfinish](octmultieightfinish.py) | [2277](expected.txt#L2277) |  |
| [octmultithreehalves](octmultithreehalves.py) | [2278](expected.txt#L2278) | [octmultithreehalves.cc](octmultithreehalves.cc) |
| [octmultisolitary](octmultisolitary.py) | [2279](expected.txt#L2279) | [octmultisolitary.cc](octmultisolitary.cc) |
| [octmultipairsieve](octmultipairsieve.py) | [2280](expected.txt#L2280) | [octmultipairsieve.cc](octmultipairsieve.cc) |
| [octmultimatchangle](octmultimatchangle.py) | [2281](expected.txt#L2281) | [octmultimatchangle.txt](octmultimatchangle.txt) |
| [octmultipartial](octmultipartial.py) | [2282](expected.txt#L2282) | [octmultipartial.cc](octmultipartial.cc) |
| [octmultibranches](octmultibranches.py) | [2283](expected.txt#L2283) |  |
| [octmultipairorbit](octmultipairorbit.py) | [2284](expected.txt#L2284) | [octmultipairorbit.cc](octmultipairorbit.cc) · [octmultipairorbit.txt](octmultipairorbit.txt) |
| [octmultithreehalf](octmultithreehalf.py) | [2285](expected.txt#L2285) | [octmultithreehalf.cc](octmultithreehalf.cc) |
| [octmultiadjoint](octmultiadjoint.py) | [2286](expected.txt#L2286) | [octmultiadjoint.cc](octmultiadjoint.cc) |
| [octmultipairrows](octmultipairrows.py) | [2287](expected.txt#L2287) | [octmultipairrows.cc](octmultipairrows.cc) |
| [octmultimatchgram](octmultimatchgram.py) | [2288](expected.txt#L2288) | [octmultimatchgram.cc](octmultimatchgram.cc) |
| [octmultibalance](octmultibalance.py) | [2289](expected.txt#L2289) | [octmultibalance.cc](octmultibalance.cc) |
| [octmultithreegram](octmultithreegram.py) | [2290](expected.txt#L2290) | [octmultithreegram.cc](octmultithreegram.cc) |
| [octmultipairtags](octmultipairtags.py) | [2291](expected.txt#L2291) | [octmultipairtags.cc](octmultipairtags.cc) · [octmultipairtags.txt](octmultipairtags.txt) |
| [octmulticoordtest](octmulticoordtest.py) | [2292](expected.txt#L2292) | [octmulticoordtest.cc](octmulticoordtest.cc) |
| [octmultithreefinish](octmultithreefinish.py) | [2293](expected.txt#L2293) | [octmultithreefinish.cc](octmultithreefinish.cc) |
| [octmultimatchmix](octmultimatchmix.py) | [2294](expected.txt#L2294) | [octmultimatchmix.cc](octmultimatchmix.cc) |
| [octmultiscalar](octmultiscalar.py) | [2295](expected.txt#L2295) | [octmultiscalar.cc](octmultiscalar.cc) |
| [octmultimatchend](octmultimatchend.py) | [2296](expected.txt#L2296) | [octmultimatchend.cc](octmultimatchend.cc) |
| [octmultipairsmall](octmultipairsmall.py) | [2297](expected.txt#L2297) | [octmultipairsmall.cc](octmultipairsmall.cc) |
| [octmultipairregular](octmultipairregular.py) | [2298](expected.txt#L2298) | [octmultipairregular.cc](octmultipairregular.cc) |
| [octmultiexception](octmultiexception.py) | [2299](expected.txt#L2299) | [octmultiexception.cc](octmultiexception.cc) |
| [octmultirational](octmultirational.py) | [2300](expected.txt#L2300) |  |
| [octmultilosspair](octmultilosspair.py) | [2301](expected.txt#L2301) | [octmultilosspair.cc](octmultilosspair.cc) |
| [octmultilossangle](octmultilossangle.py) | [2302](expected.txt#L2302) | [octmultilossangle.txt](octmultilossangle.txt) |
| [octmultipairsaturate](octmultipairsaturate.py) | [2303](expected.txt#L2303) | [octmultipairsaturate.cc](octmultipairsaturate.cc) |
| [octmultilosstags](octmultilosstags.py) | [2304](expected.txt#L2304) | [octmultilosstags.cc](octmultilosstags.cc) · [octmultilosstags.txt](octmultilosstags.txt) |
| [octmultipairwhole](octmultipairwhole.py) | [2305](expected.txt#L2305) | [octmultipairwhole.cc](octmultipairwhole.cc) |
| [octmultilossclose](octmultilossclose.py) | [2306](expected.txt#L2306) | [octmultilossclose.cc](octmultilossclose.cc) |
| [octmultihalfsigns](octmultihalfsigns.py) | [2307](expected.txt#L2307) | [octmultihalfsigns.cc](octmultihalfsigns.cc) |
| [octmultipairnine](octmultipairnine.py) | [2308](expected.txt#L2308) | [octmultipairnine.cc](octmultipairnine.cc) |
| [octmultidisjoint](octmultidisjoint.py) | [2309](expected.txt#L2309) | [octmultidisjoint.cc](octmultidisjoint.cc) |
| [octmultiintegralpair](octmultiintegralpair.py) | [2310](expected.txt#L2310) | [octmultiintegralpair.cc](octmultiintegralpair.cc) |
| [octmultilossadj](octmultilossadj.py) | [2311](expected.txt#L2311) | [octmultilossadj.cc](octmultilossadj.cc) |
| [octmultilossq](octmultilossq.py) | [2312](expected.txt#L2312) | [octmultilossq.txt](octmultilossq.txt) |
| [octmultidisjointangle](octmultidisjointangle.py) | [2313](expected.txt#L2313) | [octmultidisjointangle.cc](octmultidisjointangle.cc) · [octmultidisjointangle.txt](octmultidisjointangle.txt) |
| [octmultipairmixed](octmultipairmixed.py) | [2314](expected.txt#L2314) | [octmultipairmixed.cc](octmultipairmixed.cc) |
| [octmultisevenrows](octmultisevenrows.py) | [2315](expected.txt#L2315) | [octmultisevenrows.txt](octmultisevenrows.txt) |
| [octmultiflat](octmultiflat.py) | [2316](expected.txt#L2316) | [octmultiflat.cc](octmultiflat.cc) |
| [octmultihalfrow](octmultihalfrow.py) | [2317](expected.txt#L2317) | [octmultihalfrow.cc](octmultihalfrow.cc) |
| [octmultipairjoint](octmultipairjoint.py) | [2318](expected.txt#L2318) | [octmultipairjoint.cc](octmultipairjoint.cc) |
| [octmultihalfclose](octmultihalfclose.py) | [2319](expected.txt#L2319) | [octmultihalfclose.cc](octmultihalfclose.cc) |
| [octmultidifference](octmultidifference.py) | [2320](expected.txt#L2320) | [octmultidifference.txt](octmultidifference.txt) |
| [octmultipairpeak](octmultipairpeak.py) | [2321](expected.txt#L2321) | [octmultipairpeak.cc](octmultipairpeak.cc) · [octmultipairpeak.txt](octmultipairpeak.txt) |
| [octmultifixedphase](octmultifixedphase.py) | [2322](expected.txt#L2322) | [octmultifixedphase.cc](octmultifixedphase.cc) |
| [octmultitwins](octmultitwins.py) | [2323](expected.txt#L2323) | [octmultitwins.cc](octmultitwins.cc) · [octmultitwins.txt](octmultitwins.txt) |
| [octmultipairedshift](octmultipairedshift.py) | [2324](expected.txt#L2324) |  |
| [octmultifourmodes](octmultifourmodes.py) | [2325](expected.txt#L2325) | [octmultifourmodes.cc](octmultifourmodes.cc) |
| [octmultiphaseangle](octmultiphaseangle.py) | [2326](expected.txt#L2326) | [octmultiphaseangle.txt](octmultiphaseangle.txt) |
| [octmultisevencontact](octmultisevencontact.py) | [2327](expected.txt#L2327) | [octmultisevencontact.cc](octmultisevencontact.cc) · [octmultisevencontact.txt](octmultisevencontact.txt) |
| [octmultisevenlead](octmultisevenlead.py) | [2328](expected.txt#L2328) | [octmultisevenlead.cc](octmultisevenlead.cc) · [octmultisevenlead.txt](octmultisevenlead.txt) |
| [octmultiphaseorbits](octmultiphaseorbits.py) | [2329](expected.txt#L2329) |  |
| [octmultipairbalanced](octmultipairbalanced.py) | [2330](expected.txt#L2330) | [octmultipairbalanced.cc](octmultipairbalanced.cc) |
| [octmultifourparity](octmultifourparity.py) | [2331](expected.txt#L2331) | [octmultifourparity.cc](octmultifourparity.cc) · [octmultifourparity.txt](octmultifourparity.txt) |
| [octmultifourpure](octmultifourpure.py) | [2332](expected.txt#L2332) |  |
| [octmultiphasesplit](octmultiphasesplit.py) | [2333](expected.txt#L2333) |  |
| [octmultiphaseclose](octmultiphaseclose.py) | [2334](expected.txt#L2334) | [octmultiphaseclose.cc](octmultiphaseclose.cc) |
| [octmultisevenshift](octmultisevenshift.py) | [2335](expected.txt#L2335) | [octmultisevenshift.cc](octmultisevenshift.cc) |
| [octmultifourjoint](octmultifourjoint.py) | [2336](expected.txt#L2336) | [octmultifourjoint.cc](octmultifourjoint.cc) |
| [octmultisevenbits](octmultisevenbits.py) | [2337](expected.txt#L2337) | [octmultisevenbits.cc](octmultisevenbits.cc) |
| [octmultipairtransport](octmultipairtransport.py) | [2338](expected.txt#L2338) | [octmultipairtransport.cc](octmultipairtransport.cc) · [octmultipairtransport.txt](octmultipairtransport.txt) |
| [octmultifouravoid](octmultifouravoid.py) | [2339](expected.txt#L2339) | [octmultifouravoid.cc](octmultifouravoid.cc) |
| [octmultifourmesh](octmultifourmesh.py) | [2340](expected.txt#L2340) | [octmultifourmesh.cc](octmultifourmesh.cc) |
| [octmultifourgroups](octmultifourgroups.py) | [2341](expected.txt#L2341) | [octmultifourgroups.cc](octmultifourgroups.cc) |
| [octmultifourfinish](octmultifourfinish.py) | [2342](expected.txt#L2342) | [octmultifourfinish.cc](octmultifourfinish.cc) · [octmultifourfinish.txt](octmultifourfinish.txt) |
| [octmultiquarterloss](octmultiquarterloss.py) | [2343](expected.txt#L2343) |  |
| [octmultipairdefects](octmultipairdefects.py) | [2344](expected.txt#L2344) | [octmultipairdefects.cc](octmultipairdefects.cc) |
| [octmultisevenpeak](octmultisevenpeak.py) | [2345](expected.txt#L2345) | [octmultisevenpeak.cc](octmultisevenpeak.cc) |
| [octmultiquarterframe](octmultiquarterframe.py) | [2346](expected.txt#L2346) | [octmultiquarterframe.cc](octmultiquarterframe.cc) |
| [octmultiquarterthird](octmultiquarterthird.py) | [2347](expected.txt#L2347) |  |
| [octmultisevenlow](octmultisevenlow.py) | [2348](expected.txt#L2348) | [octmultisevenlow.cc](octmultisevenlow.cc) |
| [octmultisevenhigh](octmultisevenhigh.py) | [2349](expected.txt#L2349) | [octmultisevenhigh.cc](octmultisevenhigh.cc) · [octmultisevenhigh.txt](octmultisevenhigh.txt) |
| [octmultiquarterpropagate](octmultiquarterpropagate.py) | [2350](expected.txt#L2350) | [octmultiquarterpropagate.cc](octmultiquarterpropagate.cc) |
| [octmultiquarterfour](octmultiquarterfour.py) | [2351](expected.txt#L2351) | [octmultiquarterfour.cc](octmultiquarterfour.cc) |
| [octmultisevenpieces](octmultisevenpieces.py) | [2352](expected.txt#L2352) | [octmultisevenpieces.cc](octmultisevenpieces.cc) · [octmultisevenpieces.txt](octmultisevenpieces.txt) |
| [octmultisevenlastx](octmultisevenlastx.py) | [2353](expected.txt#L2353) | [octmultisevenlastx.cc](octmultisevenlastx.cc) · [octmultisevenlastx.txt](octmultisevenlastx.txt) |
| [octmultiquarterlink](octmultiquarterlink.py) | [2354](expected.txt#L2354) | [octmultiquarterlink.cc](octmultiquarterlink.cc) |
| [octmultisevenforty](octmultisevenforty.py) | [2355](expected.txt#L2355) | [octmultisevenforty.cc](octmultisevenforty.cc) |
| [octmultiquarterglobal](octmultiquarterglobal.py) | [2356](expected.txt#L2356) | [octmultiquarterglobal.cc](octmultiquarterglobal.cc) |
| [octmultipairisolate](octmultipairisolate.py) | [2357](expected.txt#L2357) | [octmultipairisolate.cc](octmultipairisolate.cc) |
| [octmultipairfive](octmultipairfive.py) | [2358](expected.txt#L2358) | [octmultipairfive.cc](octmultipairfive.cc) |
| [octmultisevenloss](octmultisevenloss.py) | [2359](expected.txt#L2359) | [octmultisevenloss.cc](octmultisevenloss.cc) · [octmultisevenloss.txt](octmultisevenloss.txt) |
| [octmultisevenend](octmultisevenend.py) | [2360](expected.txt#L2360) |  |
| [octmultiquartermatch](octmultiquartermatch.py) | [2361](expected.txt#L2361) | [octmultiquartermatch.cc](octmultiquartermatch.cc) |
| [octmultipairtwoshift](octmultipairtwoshift.py) | [2362](expected.txt#L2362) | [octmultipairtwoshift.cc](octmultipairtwoshift.cc) · [octmultipairtwoshift.txt](octmultipairtwoshift.txt) |
| [octmultiquarterequal](octmultiquarterequal.py) | [2363](expected.txt#L2363) | [octmultiquarterequal.cc](octmultiquarterequal.cc) |
| [octmultiquarterlarge](octmultiquarterlarge.py) | [2364](expected.txt#L2364) |  |
| [octmultiquarterouter](octmultiquarterouter.py) | [2365](expected.txt#L2365) | [octmultiquarterouter.cc](octmultiquarterouter.cc) |
| [octmultipairtworanks](octmultipairtworanks.py) | [2366](expected.txt#L2366) | [octmultipairtworanks.cc](octmultipairtworanks.cc) · [octmultipairtworanks.txt](octmultipairtworanks.txt) |
| [octmultiquartergram](octmultiquartergram.py) | [2367](expected.txt#L2367) | [octmultiquartergram.cc](octmultiquartergram.cc) |
| [octmultiquarterfull](octmultiquarterfull.py) | [2368](expected.txt#L2368) | [octmultiquarterfull.cc](octmultiquarterfull.cc) |
| [octmultiquarterdouble](octmultiquarterdouble.py) | [2369](expected.txt#L2369) | [octmultiquarterdouble.cc](octmultiquarterdouble.cc) |
| [octmultiquarterapart](octmultiquarterapart.py) | [2370](expected.txt#L2370) | [octmultiquarterapart.cc](octmultiquarterapart.cc) |
| [octmultipairtrace](octmultipairtrace.py) | [2371](expected.txt#L2371) | [octmultipairtrace.cc](octmultipairtrace.cc) |
| [octmultiquarternear](octmultiquarternear.py) | [2372](expected.txt#L2372) |  |
| [octmultiquartercommon](octmultiquartercommon.py) | [2373](expected.txt#L2373) | [octmultiquartercommon.cc](octmultiquartercommon.cc) |
| [octmultiquartereight](octmultiquartereight.py) | [2374](expected.txt#L2374) | [octmultiquartereight.cc](octmultiquartereight.cc) |
| [octmultiquarterangle](octmultiquarterangle.py) | [2375](expected.txt#L2375) |  |
| [octmultiquarterzero](octmultiquarterzero.py) | [2376](expected.txt#L2376) | [octmultiquarterzero.cc](octmultiquarterzero.cc) |
| [octmultiquarterminus](octmultiquarterminus.py) | [2377](expected.txt#L2377) | [octmultiquarterminus.cc](octmultiquarterminus.cc) |
| [octmultiquartercost](octmultiquartercost.py) | [2378](expected.txt#L2378) |  |
| [octmultiquarterpartner](octmultiquarterpartner.py) | [2379](expected.txt#L2379) | [octmultiquarterpartner.cc](octmultiquarterpartner.cc) |
| [octmultiquarterrealcost](octmultiquarterrealcost.py) | [2380](expected.txt#L2380) |  |
| [octmultiquarterreal](octmultiquarterreal.py) | [2381](expected.txt#L2381) | [octmultiquarterreal.cc](octmultiquarterreal.cc) |
| [octmultiquartercharge](octmultiquartercharge.py) | [2382](expected.txt#L2382) |  |
| [octmultipairbudget](octmultipairbudget.py) | [2383](expected.txt#L2383) | [octmultipairbudget.cc](octmultipairbudget.cc) · [octmultipairbudget.txt](octmultipairbudget.txt) |
| [octmultiquarterclose](octmultiquarterclose.py) | [2384](expected.txt#L2384) | [octmultiquarterclose.cc](octmultiquarterclose.cc) |
| [octmultipairhigh](octmultipairhigh.py) | [2385](expected.txt#L2385) | [octmultipairhigh.cc](octmultipairhigh.cc) |
| [octmultipairfinaleight](octmultipairfinaleight.py) | [2386](expected.txt#L2386) |  |
| [octmultipaircontact](octmultipaircontact.py) | [2387](expected.txt#L2387) | [octmultipaircontact.cc](octmultipaircontact.cc) |
| [octmultipairhalf](octmultipairhalf.py) | [2388](expected.txt#L2388) | [octmultipairhalf.cc](octmultipairhalf.cc) |
| [octmultipairweak](octmultipairweak.py) | [2389](expected.txt#L2389) | [octmultipairweak.cc](octmultipairweak.cc) · [octmultipairweak.txt](octmultipairweak.txt) |
| [octmultipairshapes](octmultipairshapes.py) | [2390](expected.txt#L2390) | [octmultipairshapes.cc](octmultipairshapes.cc) · [octmultipairshapes.txt](octmultipairshapes.txt) |
| [octmultipairlimits](octmultipairlimits.py) | [2391](expected.txt#L2391) |  |
| [octmultipairweights](octmultipairweights.py) | [2392](expected.txt#L2392) |  |
| [octmultipairresidue](octmultipairresidue.py) | [2393](expected.txt#L2393) | [octmultipairresidue.cc](octmultipairresidue.cc) |
| [octmultipairsigncost](octmultipairsigncost.py) | [2394](expected.txt#L2394) | [octmultipairsigncost.cc](octmultipairsigncost.cc) |
| [octmultipairlocalsets](octmultipairlocalsets.py) | [2395](expected.txt#L2395) | [octmultipairlocalsets.cc](octmultipairlocalsets.cc) |
| [octmultipairquartercost](octmultipairquartercost.py) | [2396](expected.txt#L2396) |  |
| [octmultipairglobal](octmultipairglobal.py) | [2397](expected.txt#L2397) | [octmultipairglobal.cc](octmultipairglobal.cc) |
| [octmultipairtwocost](octmultipairtwocost.py) | [2398](expected.txt#L2398) |  |
| [octmultipaircodes](octmultipaircodes.py) | [2399](expected.txt#L2399) | [octmultipaircodes.cc](octmultipaircodes.cc) |
| [octmultipairlastangle](octmultipairlastangle.py) | [2400](expected.txt#L2400) |  |
| [octmultifamilies](octmultifamilies.py) | [2401](expected.txt#L2401) |  |
| [he40](he40.py) | [2402–2410](expected.txt#L2402-L2410) | [he40.cc](he40.cc) · [he40.json](he40.json) |
