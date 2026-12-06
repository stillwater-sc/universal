#pragma once
// decimal_trig_kernel.hpp: decimal-native argument reduction and series for the dfloat
// trigonometric and inverse trigonometric functions (#2173)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// The kernels run in the fixed-point engine of exp and log (decimal_kernel.hpp): a value is an
// integer V read as V 10^-P, and every kernel returns V with a bound on its error, for the same
// Ziv test.
//
// Reduction by pi/2 (Payne-Hanek, on decimal digits).  For |x| = N 10^q, y = |x| 2/pi is wanted
// modulo 4, the quadrant, and its fraction f, |f| <= 1/2, from which r = f pi/2 and |x| = k pi/2 + r.
// The digit d_j of 2/pi at 10^-j contributes N d_j 10^(q - j) to y, a multiple of 100, so of 4,
// once j <= q - 2: those digits are never read, and decimal128's 10^6111 needs only the window of
// 2/pi from digit q - 1.  The window ends F digits past the units of y, F >= P + 14, so y is known
// to 2 units of 10^-F.  When |f| has leading zeros (x near a multiple of pi/2), F grows by as many
// and the window is read again: r keeps P + 12 significant digits however much cancels.  The
// closest arguments to a multiple of pi/2 cancel 10, 19 and 38 digits of y in decimal32, decimal64
// and decimal128 (decimal128 9308532438209917461067659354862169e4639), well inside the stored digits.
//
// 2/pi is stored to 6600 fraction digits: every dfloat with es <= 12 (decimal128 and narrower,
// whatever ndigits) reaches at most 10^6144, and its window ends before digit 6144 + 210 + 14 plus
// the cancellation.  A wider exponent field (es > 12, such as dfloat<7,27>) can hold arguments
// past the stored digits: there sin, cos and tan return a quiet NaN with errno EDOM, since no
// digit of the answer is known.
//
// The series, for |r| <= pi/4:
//   sin r = r S(r^2),  S = sum (-1)^n r^(2n) / (2n + 1)!   (r exact or relative, so tiny r keeps
//                                                         its relative accuracy)
//   cos r = sum (-1)^n r^(2n) / (2n)!                     (>= 0.707, absolute is relative)
//   tan r = r S / C, and cot r = C / (r S) after an odd quadrant
// atan(y), 0 <= y <= 1: y is moved by the exact decimal b = i/10 nearest it, t = (y - b) / (1 + y b),
// |t| <= 0.05, atan(y) = atan(b) + atan(t); a small z < 0.1 keeps the factor form z A(z^2).
#include <cerrno>
#include <cstdint>
#include <array>
#include <universal/number/dfloat/math/decimal_kernel.hpp>

namespace sw { namespace universal { namespace dfloat_kernel {

// pi/2
inline constexpr char pi_half_digits[] =
	"1570796326794896619231321691639751442098584699687552910487472296153908"
	"2031431044993140174126710585339910740432566411533235469223047752911158"
	"6267970406424055872514205135096926055277982231147447746519098221440548"
	"783296672306423";
inline constexpr unsigned pi_half_int = 1;
// atan(1/10)
inline constexpr char atan0p1_digits[] =
	"0996686524911620273784461198780205902432783225043146480155087768100277"
	"4744755065442061262443428637157955838640882739896956792706656315691279"
	"0302072085283902831243223413145208999120311776451880754271138281128823"
	"59360517311328";
inline constexpr unsigned atan0p1_int = 0;
// atan(2/10)
inline constexpr char atan0p2_digits[] =
	"1973955598498807583700497651947902934475851037878521015176889402410339"
	"6997824378573269782803728804411262811807369136010445647988679423935574"
	"7565495216303270052210747001564501556006128618552663325731869280664389"
	"68061895284058";
inline constexpr unsigned atan0p2_int = 0;
// atan(3/10)
inline constexpr char atan0p3_digits[] =
	"2914567944778670919956046214328911935031675990120654192722060830872990"
	"1491050899807151364870876252404823435574102724740822586837509447738617"
	"9661899494078610666487831098251287694146624821436400961968129664384728"
	"54964008755450";
inline constexpr unsigned atan0p3_int = 0;
// atan(4/10)
inline constexpr char atan0p4_digits[] =
	"3805063771123648863035879168104331044974057136581008375763056223242004"
	"5782900310235886344609587293517803485732642567894881557567283982959243"
	"5206848162190198217856123493828658419523470777706986963080427300294413"
	"27017412812684";
inline constexpr unsigned atan0p4_int = 0;
// atan(5/10)
inline constexpr char atan0p5_digits[] =
	"4636476090008061162142562314612144020285370542861202638109330887201978"
	"6416574170530060028398488789255652985225119083751350581818162501115547"
	"1530569944105620719336266164880101532502755987925805516853889167478237"
	"28653879391801";
inline constexpr unsigned atan0p5_int = 0;
// atan(6/10)
inline constexpr char atan0p6_digits[] =
	"5404195002705841554435783646085999101351482514625923881163602334095989"
	"8198391015308247454866682727563170221713828345828747797573139258558097"
	"2352891417916544161293938287902974554803195173098688100543282319895993"
	"77306773816863";
inline constexpr unsigned atan0p6_int = 0;
// atan(7/10)
inline constexpr char atan0p7_digits[] =
	"6107259643892086165437588764902360938185030661288276158428677300002315"
	"2429051752592445665000452832950428011235007530022797144279817972702829"
	"5148995591426307266213535189762373590441280003964396649772249876098800"
	"99969960671336";
inline constexpr unsigned atan0p7_int = 0;
// atan(8/10)
inline constexpr char atan0p8_digits[] =
	"6747409422235526630565209736098136150740062548407124231209217049693088"
	"9583105353589177981690204129388402574983073742563085088668430952040476"
	"8459713883075537089286920204920628759395064456588621349856747767882027"
	"56965430760147";
inline constexpr unsigned atan0p8_int = 0;
// atan(9/10)
inline constexpr char atan0p9_digits[] =
	"7328151017865065916407920727342802519857556793582560863105069319282124"
	"7126655794396617801112162468810540825000428495315888043308719942299846"
	"2989164666194192233404515238941572069149805146539477746809435184756995"
	"42449374688255";
inline constexpr unsigned atan0p9_int = 0;
// 2/pi, 6600 fraction digits
inline constexpr char two_over_pi_digits[] =
	"6366197723675813430755350534900574481378385829618257949906693762355871905369061403604552110650123438"
	"2429137090703183214757164738445831461151186964292679935691695986774963631029231098558770123075486957"
	"1584869590646773449560966894516047329520456890799022863761847560347610695824481957643747751376342114"
	"8923997857736009946893909578384435932923871322996246679458512187977946087515262991462678569641559834"
	"9655739443993547239679984977150234068471543372447007506864218619014795203895784145903733507223720997"
	"7986541221308627102012881299111265588664091786992478392663362424067212143992535647949995331146617741"
	"1190202800649627102575553982852435204887975045907255110589515625322721858319139270452497092562798431"
	"0009800119103942835622761118714052610084006527098408369924642496224582481258593635699383676574084630"
	"1630224803486106427208868636563029898330890390985141599500621317563255927089637433019188293314876162"
	"7999036306308313973881574359312348693702561467580466501828237733105250746001044908718846128450398017"
	"5467178015050224334526846781039032512899766493337258042449414751425245454676866856827898784051700231"
	"3344212478434378039358226874839818986041726495262070323357771919883998021017550264517783533227384203"
	"1411660605641619571954025552643104787972293641559983147675623923749510882475017289087572054650210449"
	"5512155015552442725627061736331311410773370719822428316154424141095598498050398299710518809437638233"
	"7204659318564742310849623017797828087159079169637961309179080866598414261272614176015362759498870766"
	"3550527638660278576191078827507346271124191191818014135830332075273547517510644992598122398623208763"
	"3439500414050851617292632199487874751103786265384884136817763421991401517095477717414647751131714943"
	"7513738812920948583351694228474545367717840732729167856660035132317325413991163989834597161069802439"
	"5747563783532201348122152218924928632377279070412913252567592389992897533406974279593900041580027355"
	"2015914689439843209601095604349981941915169427304455979561307598970833398445968331561510713897214201"
	"8273824334685917233826893308141941570224808347357296398248847013273576083883174283099861995234744265"
	"4438746478681498981684113248770073848993399646445982662241518787045597251319843104331119604031321440"
	"0935309195163416095504622978172370404764021735199355618619684993180642829141202090884094407009325269"
	"2719037244201312620437495654558581223170428720334471819506898583921895909169792436803748503147673331"
	"5835451359617434746665590269378056380145493087669724555226553229036921103893802421928511121482613511"
	"3212868395093986627396320130795402696716585873403312646741325734464292398059941247927893503377683936"
	"6623816609002573577251457761535534246035190865800682588270075098242366434867431431756904939025326844"
	"5319946237663875628794027549769202300767908227601528735702488135496941450272334166260691884352468871"
	"8374733025954074999899483421246639322440556857817840645953811081004564428099408695898041546694561549"
	"1440398699572694247248284696191559747554622769231394009222822857625455452809474080429640229943691244"
	"6288787201591299038120066783408849213856750946017418705858262638876044923390683972388343651345866767"
	"6710775516573326226602679252865660840358284691449537042827138070404453803202797907368942795849952206"
	"3103923813588323419002390145062596137577816823271545742732168001260382378973757010179402699657163459"
	"0057692132853298278046539782710157576961443621753342113169736881397937464605865291440991066664198125"
	"6262937430212056363311952365914677373969095041053999131982807264785728493256190305158993633156469638"
	"9913055159672679975794999086079592749066517840732215833310083694540274155569138729890398901132030674"
	"2775033463889167929771898962465527324558332269773940677143895329495706496097380079912397616087584539"
	"3370944547057996553086166642536993174549674024490443445284799453385138839767359770971823662513335961"
	"9215284700046448466688207650317214211716964537612464536449981273543707833961775387231396389593123542"
	"1188180612215965603954795363534619346608898674496349016056160364714968488180923013389589015259761553"
	"6762347369246378529097735626450064957242513278129553356852613822552604700814043498382328044950174390"
	"7262136074962957736145359121552688401812676731807795183670695816711516974110469628984237566410929131"
	"5178727745965157988598137302108943666371922899199432245076029328753781071773401823207809970265224819"
	"5064645374613596811501808342213765763962051930909818636472528893136204666462602839350229734918194524"
	"8164486865523662424644662928000333224458424725121305034783806409852866455430645921887973083108526576"
	"4806379840442531322083038333940122031638233993192874696115935420553295828083230559020171690393905882"
	"8406570789753801723666345811344129973441741862895023166454652964818312398788626536088635221831772531"
	"3112022098452835560749684843697956416402086198723884548830160228438536265725429817596639077743155683"
	"1737024711320889480459456997009569949148525280870669443026582393090438296626409375149745165284389943"
	"5886028522956416290574165671882288906191921526051038316496010137872192881046936919600408193224985213"
	"5185898712762007247321500615211518093733678200854275908365162245727151516834482297999703159027607396"
	"8412968258855407645552590256083904221958317514056561658122060633585712930616240824132475663462810883"
	"4500107966557500611154944243245822779368412896310909096866054569374679708653612376212299226107403720"
	"6635685476856572517485364246286148562481591390473706011912314425067879843236736893905340190986876069"
	"8018057846655313848329634694380409485211617775117634140137817705336522505229838055321240917258773786"
	"7331407065312966060840717690577582872486868087025968785779758612888875063395297804763760536201772855"
	"9434514484332717575843377559207659149559089324114524052594782085048207311225397828474651113026395324"
	"0214062092666393757636088722525781808485191589378859549650330728954409441084399247660822752938895934"
	"3205346427351453154717144789294690144267408674252804779591229358336767626638335471411764967487286911"
	"9500244157842592783429824802435684913665577495386198359728113924945733864478829297238183436293447514"
	"5162527400660425070307404865430354785229807996880043106707323787925990249072973917468524336484087808"
	"3597927649776195004684236737655963155782310073848647616612373817521123575451229295031446107118845732"
	"9296787943122255052072353754656242870147328545051868489704377141604438528730510604804680902117171586"
	"2237843281975363627630427680158185847665600862693440716385274915679945373643476128023186548412514449"
	"4279552705614570101633483924325934076124852744988912724203380494760762586528943755489818522949091235"
	"1593201640757943654694970357672496226916764952013225379992878526321545524216983157380033821312125404";
inline constexpr unsigned two_over_pi_int = 0;

inline constexpr unsigned two_over_pi_fraction_digits = 6600;

// atan(i/10) for i = 1..9; atan(1) is pi/4
inline constexpr const char* atan_table[10] = { nullptr,
	atan0p1_digits, atan0p2_digits, atan0p3_digits, atan0p4_digits, atan0p5_digits,
	atan0p6_digits, atan0p7_digits, atan0p8_digits, atan0p9_digits };

// pi/2 to P and Q fraction digits (an error below a unit)
template<typename Eng>
inline const typename Eng::Int& pi_half_P() {
	static const typename Eng::Int c = Eng::constant(pi_half_digits, pi_half_int, Eng::Q - 7);
	return c;
}
template<typename Eng>
inline const typename Eng::Int& pi_half_Q() {
	static const typename Eng::Int c = Eng::constant(pi_half_digits, pi_half_int, Eng::Q);
	return c;
}

// atan(i/10) to P fraction digits, i = 0..10 (an error below a unit)
template<typename Eng>
inline const typename Eng::Int& atan_tenth(unsigned i) {
	using Int = typename Eng::Int;
	static const std::array<Int, 11> table = [] {
		std::array<Int, 11> t{};
		t[0] = Int(0);
		for (unsigned k = 1; k < 10; ++k) t[k] = Eng::constant(atan_table[k], 0, Eng::Q - 7);
		t[10] = pi_half_P<Eng>() / Int(2);
		return t;
	}();
	return table[i];
}

// The reduction of |x| = N 10^q >= 0.78 by pi/2: |x| = k pi/2 + r with |r| <= pi/4 (and a hair,
// when y lies within 2 units of 10^-F of a half).  r = (-1)^rneg R 10^qR, R of P + 12 digits with
// an error of eR units; quadrant = k mod 4.  False when the stored digits of 2/pi end first.
template<unsigned P, unsigned ND, typename EInt>
inline bool reduce_pi_half(const EInt& Nx, int q, unsigned& quadrant, bool& rneg, EInt& Rout, int& qR, unsigned long long& eR) {
	constexpr unsigned Fmax = P + ND + 40;                       // up to ND + 26 digits of cancellation
	constexpr unsigned Q = P + 7;
	using Int = decimal_int<3 * ND + 2 * P + 60>;
	Int N(0);
	for (unsigned i = 0; i < EInt::nbits && i < Int::nbits; ++i) if (Nx.at(i)) N.setbit(i, true);
	const unsigned nN = digits_of(N);
	const long long top1 = static_cast<long long>(q) + nN;       // |x| < 10^top1, top1 >= 0
	const long long j0 = (q - 1 > 1) ? q - 1 : 1;
	const Int ten(10), billion(1000000000);
	unsigned F = P + 14;
	for (;;) {
		const long long j1 = top1 + F;                           // the last digit of the window
		if (j1 > static_cast<long long>(two_over_pi_fraction_digits)) return false;
		// D = the digits j0..j1 of 2/pi, nine at a time
		Int D(0);
		long long j = j0;
		for (; j + 8 <= j1; j += 9) {
			long long chunk = 0;
			for (int t = 0; t < 9; ++t) chunk = chunk * 10 + (two_over_pi_digits[j - 1 + t] - '0');
			D = D * billion + Int(chunk);
		}
		for (; j <= j1; ++j) D = D * ten + Int(static_cast<long long>(two_over_pi_digits[j - 1] - '0'));
		// y = N D 10^(q - j1) modulo 4, and y 10^F = N D / 10^nN: T, short of it by less than 2
		const Int pF = pow10_of<Int>(F);
		Int T = (N * D) / pow10_of<Int>(nN);
		T = T % (Int(4) * pF);
		Int k = (T + pF / Int(2)) / pF;                          // the nearest multiple of pi/2
		Int f = T - k * pF;
		rneg = f.isneg();
		if (rneg) f = -f;
		quadrant = static_cast<unsigned>(static_cast<long long>(k % Int(4)));
		const unsigned nf = digits_of(f);
		if (nf < P + 14) {                                       // |f| < 10^(P + 13): x is near k pi/2
			if (F >= Fmax) return false;
			F += (P + 14 - nf) + 2;
			if (F > Fmax) F = Fmax;
			continue;
		}
		// r = f pi/2 10^-F; pi/2 to Q digits: R's error is 2 pi/2 + 1 + |f| 10^-Q units
		Int pih(0);
		for (unsigned i = 0; i < 1 + Q; ++i) pih = pih * ten + Int(static_cast<long long>(pi_half_digits[i] - '0'));
		const Int pQ = pow10_of<Int>(Q);
		Int R = (f * pih) / pQ;
		const unsigned nR = digits_of(R);
		const unsigned cut = nR - (P + 12);                      // nR >= P + 14
		const Int pc = pow10_of<Int>(cut);
		const Int E = (Int(5) + f / pQ) / pc + Int(2);
		R /= pc;
		qR = static_cast<int>(cut) - static_cast<int>(F);
		eR = static_cast<unsigned long long>(static_cast<long long>(E));
		Rout = EInt(0);
		for (unsigned i = 0; i < Int::nbits && i < EInt::nbits; ++i) if (R.at(i)) Rout.setbit(i, true);
		return true;
	}
}

// sin r = r S(r^2) and cos r, for r = R 10^qR, |r| <= 0.79, R with a relative error of eR units:
// S and C to P digits, with their errors
template<typename Eng>
inline void sin_cos_series(const typename Eng::Int& R, int qR, typename Eng::Int& Sf, unsigned long long& eS, typename Eng::Int& C, unsigned long long& eC) {
	using Int = typename Eng::Int;
	bool inexact{ false };
	const Int X = Eng::scale(R, qR + static_cast<int>(Eng::Q) - 7, inexact);   // |r| 10^P: error <= 2
	const Int X2 = Eng::mul(X, X);                                             // error <= 5
	Int pos(Eng::S()), negsum(0), t(Eng::S());
	unsigned long long nterms = 0;
	for (long long n = 1; ; ++n) {                                             // S
		t = (t * X2) / (Eng::S() * Int((2 * n) * (2 * n + 1)));
		if (t.iszero()) break;
		if (n & 1) negsum += t; else pos += t;
		++nterms;
	}
	Sf = pos - negsum;
	eS = 2 * nterms + 6;
	pos = Eng::S(); negsum = Int(0); t = Eng::S(); nterms = 0;
	for (long long n = 1; ; ++n) {                                             // C
		t = (t * X2) / (Eng::S() * Int((2 * n - 1) * (2 * n)));
		if (t.iszero()) break;
		if (n & 1) negsum += t; else pos += t;
		++nterms;
	}
	C = pos - negsum;
	eC = 2 * nterms + 6;
}

// the factor A with atan(z) = z A(z^2), for 0 < z < 0.1, z = Z 10^qz: A near 1
template<typename Eng>
inline typename Eng::Int atan_factor(const typename Eng::Int& Z, int qz, unsigned long long& err) {
	using Int = typename Eng::Int;
	bool inexact{ false };
	const Int X = Eng::scale(Z, qz + static_cast<int>(Eng::Q) - 7, inexact);   // error <= 2
	const Int X2 = Eng::mul(X, X);                                             // error <= 1
	Int pos(Eng::S()), negsum(0), pw(Eng::S());
	unsigned long long nterms = 0;
	for (long long n = 1; ; ++n) {
		pw = Eng::mul(pw, X2);
		const Int term = pw / Int(2 * n + 1);
		if (term.iszero()) break;
		if (n & 1) negsum += term; else pos += term;
		++nterms;
	}
	err = 3 * nterms + 4;
	return pos - negsum;
}

// atan(y) for 0 <= y = Y 10^-P <= 1 with an error of eY units: the value to P digits and its error
template<typename Eng>
inline typename Eng::Int atan_fixed(const typename Eng::Int& Y, unsigned long long eY, unsigned long long& err) {
	using Int = typename Eng::Int;
	const Int& S = Eng::S();
	const unsigned i = static_cast<unsigned>(static_cast<long long>((Y * Int(10) + S / Int(2)) / S));   // 0..10
	Int T(Y);
	bool tneg = false;
	unsigned long long eT = eY;
	if (i > 0) {
		// t = (y - b) / (1 + y b), b = i/10 exact: |t| <= 0.05, dt/dy <= 1 + b^2 <= 2
		const Int B = Int(static_cast<long long>(i)) * Eng::p10(Eng::Q - 8);
		Int num = Y - B;
		tneg = num.isneg();
		if (tneg) num = -num;
		T = Eng::div(num, S + Eng::mul(Y, B));
		eT = 2 * eY + 3;
	}
	const Int T2 = Eng::mul(T, T);
	Int pos(T), negsum(0), pw(T);
	unsigned long long nterms = 0;
	for (long long n = 1; ; ++n) {
		pw = Eng::mul(pw, T2);
		const Int term = pw / Int(2 * n + 1);
		if (term.iszero()) break;
		if (n & 1) negsum += term; else pos += term;
		++nterms;
	}
	const Int At = pos - negsum;
	err = eT + 3 * nterms + 4;
	if (i == 0) return At;
	return tneg ? atan_tenth<Eng>(i) - At : atan_tenth<Eng>(i) + At;
}

// atan(z) for 0 < z = Z 10^qz <= 1, Z with a relative error of eZ units: V 10^e with an error of
// err units.  z < 0.1 keeps the factor form (relative); otherwise e = -P.
template<typename Eng>
inline typename Eng::Int atan_ratio(const typename Eng::Int& Z, int qz, unsigned long long eZ, int& e, typename Eng::Int& err) {
	using Int = typename Eng::Int;
	const int ip = static_cast<int>(Eng::Q) - 7;
	const int top = qz + static_cast<int>(Eng::count_digits(Z)) - 1;
	if (top <= -2) {
		unsigned long long ea{ 0 };
		const Int A = atan_factor<Eng>(Z, qz, ea);
		e = qz - ip;
		err = Z * Int(static_cast<long long>(ea)) + Int(static_cast<long long>(eZ + 2)) * Eng::S();
		// atan(z) < z.  When the series vanished (z^2 below a unit) V would be z itself, and a z that
		// is an exact rounding midpoint (atan2(-997735e-48, 4e15) in decimal32: 2.4943375e-58) would
		// round up, away from the true value just below it: keep V below z.
		if (A == Eng::S()) return Z * A - Int(1);
		return Z * A;
	}
	bool inexact{ false };
	const Int Y = Eng::scale(Z, qz + ip, inexact);               // qz + P <= 0: error <= eZ + 1
	unsigned long long ea{ 0 };
	const Int V = atan_fixed<Eng>(Y, eZ + 1, ea);
	e = -ip;
	err = Int(static_cast<long long>(ea));
	return V;
}

// V 10^e with error err as a fixed-point value to P digits, e <= -P
template<typename Eng>
inline typename Eng::Int to_fixed(const typename Eng::Int& V, int e, typename Eng::Int& err) {
	using Int = typename Eng::Int;
	bool inexact{ false };
	const int sh = e + static_cast<int>(Eng::Q) - 7;
	const Int F = Eng::scale(V, sh, inexact);
	err = Eng::scale(err, sh, inexact) + Int(2);
	return F;
}

}}} // namespace sw::universal::dfloat_kernel
