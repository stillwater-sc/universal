// pow_hyperbolic.cpp: hfloat pow, hypot, fmod, remainder and the hyperbolic functions are hex-native (#2175)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// fmod, remainder, hypot, pow, sinh, cosh, tanh, asinh, acosh and atanh were hfloat(std::f(double(x))):
// hfp64's 56 and hfp128's 112 fraction bits were cut to 53, and the double result was rounded to
// nearest before it was truncated.
//
// The reference shares nothing with hfloat or double: each expected value is the exact function
// value truncated toward zero to ndigits hex digits, as System/360 truncates.  fmod and remainder
// are computed in exact rationals, the others with mpmath at 3000 bits.  The arguments are random
// hfloats across each function's domain, plus fmod and remainder across an exponent gap of 440
// bits, hypot past maxpos, pow near 1 with a large exponent, and the inverse functions near their
// edges.  A value is written sign:exponent:fraction, the hfloat 0.fraction 16^exponent.
#include <universal/utility/directives.hpp>
#include <cerrno>
#include <cstdint>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <string>

#include <universal/number/hfloat/hfloat.hpp>
#include <universal/verification/test_suite.hpp>

namespace {

using namespace sw::universal;

struct Case { const char* fn; const char* x; const char* y; const char* expected; };

// generated with exact rationals and mpmath at 3000 bits; the expected values are truncated to
// ndigits hex digits
const Case hfp32_cases[] = {
	{ "fmod", "+:28:F8DE23", "-:37:B1ABDA", "+:28:F8DE23" },
	{ "fmod", "+:-46:EBBE8F", "+:-1:694E84", "+:-46:EBBE8F" },
	{ "fmod", "+:2:2B30E3", "+:0:F85DE8", "+:0:80BF20" },
	{ "fmod", "+:54:FE4A88", "+:-57:BF795E", "+:-57:BB1E74" },
	{ "remainder", "-:37:7C0697", "-:-57:476244", "-:-57:1EA0F4" },
	{ "remainder", "-:40:2D58D9", "+:-16:626626", "+:-17:C7D280" },
	{ "remainder", "-:-1:3FD0CC", "+:-1:2CAAC1", "-:-1:13260B" },
	{ "remainder", "-:52:BF58E9", "+:-57:2151C5", "+:-58:46B3C0" },
	{ "hypot", "-:34:4DE9CD", "+:30:A10E66", "+:34:4DE9CD" },
	{ "hypot", "+:60:839043", "+:-24:A9682D", "+:60:839043" },
	{ "hypot", "+:28:A2AD05", "+:28:346E6E", "+:28:AAEAA6" },
	{ "hypot", "+:63:399F68", "-:62:8B6202", "+:63:3A4707" },
	{ "pow", "+:-2:986936", "-:0:226A41", "+:1:242736" },
	{ "pow", "+:4:E38CF5", "+:0:C06A46", "+:3:EE8F20" },
	{ "pow", "+:1:E19F15", "+:2:7729AF", "+:63:FFFFFF" },
	{ "pow", "-:1:FB755D", "+:1:700000", "-:7:E1DA19" },
	{ "pow", "+:0:FFFFF8", "-:5:200030", "+:1:11082C" },
	{ "sinh", "+:0:4FD75C", "", "+:0:512453" },
	{ "sinh", "+:-5:D727FA", "", "+:-5:D727FA" },
	{ "sinh", "-:2:D94F18", "", "-:63:FFFFFF" },
	{ "cosh", "-:-1:959CD8", "", "+:1:1002BB" },
	{ "cosh", "+:-3:9D6671", "", "+:1:100000" },
	{ "cosh", "-:2:24ECF2", "", "+:14:1352FB" },
	{ "tanh", "-:-1:BD86A1", "", "-:-1:BD6408" },
	{ "tanh", "+:-3:393A5A", "", "+:-3:393A59" },
	{ "tanh", "+:2:EE4CE1", "", "+:0:FFFFFF" },
	{ "tanh", "+:-4:D5E8BC", "", "+:-4:D5E8BB" },
	{ "asinh", "+:-2:4895AF", "", "+:-2:4895AE" },
	{ "asinh", "-:0:6FE254", "", "-:0:6C98FA" },
	{ "atanh", "-:-3:46DE34", "", "-:-3:46DE34" },
	{ "atanh", "+:-1:94B6B1", "", "+:-1:94C76E" },
	{ "asinh", "-:34:B7AA32", "", "-:2:5EA10C" },
	{ "asinh", "+:-21:D1DE6A", "", "+:-21:D1DE69" },
	{ "acosh", "+:1:F2CF83", "", "+:1:36968A" },
	{ "acosh", "+:32:111B24", "", "+:2:56B5D2" },
	{ "acosh", "+:1:100100", "", "+:-1:5A8200" },
	{ "acosh", "+:1:10FFFF", "", "+:0:5A0B49" },
	{ "atanh", "+:0:FFFFFE", "", "+:1:851591" },
	{ "atanh", "-:0:100000", "", "-:0:100558" },
};

const Case hfp64_cases[] = {
	{ "fmod", "+:6:E1C703BA27DB94", "+:8:E01EC0FE376BB8", "+:6:E1C703BA27DB94" },
	{ "fmod", "-:-37:2304C082B2EA74", "+:21:8451FBDBAB2F22", "-:-37:2304C082B2EA74" },
	{ "fmod", "-:1:333B7597C201C6", "-:1:BC8D9950555391", "-:1:333B7597C201C6" },
	{ "fmod", "+:55:D3603B45021AF0", "+:-59:E76FBD7E13916E", "+:-59:AAD159CD5A67CC" },
	{ "remainder", "-:-51:E999E5373BB578", "+:-31:1E46830C60DE83", "-:-51:E999E5373BB578" },
	{ "remainder", "+:29:E86BE62E62EB12", "-:-21:1D9D6F9FFA6888", "-:-22:2AAAB69584EB80" },
	{ "remainder", "+:-2:3EFC3757134939", "-:-3:86A7AD243FFB4B", "+:-3:412DB97374B483" },
	{ "remainder", "-:50:719FFE7E6829C6", "+:-57:F7E03D057238E8", "+:-57:4B08D62D853810" },
	{ "hypot", "-:36:398DA0A5FAEAC8", "-:52:4C410A114D234A", "+:52:4C410A114D234A" },
	{ "hypot", "+:51:D7585658994436", "+:-17:8F57006346FE07", "+:51:D7585658994436" },
	{ "hypot", "-:-31:DC2F9B04D7E047", "-:-30:A499560247A9BF", "+:-30:A52C5A2793EF71" },
	{ "hypot", "+:62:8E4318E5F00D03", "-:63:AB641A892B07F6", "+:63:AB9F1B1B551D2E" },
	{ "pow", "+:-2:376D7367BF8D88", "+:0:2D293AA8B779B6", "+:0:497B1A34DDFBB7" },
	{ "pow", "+:-4:C0CB3F31D06761", "+:-1:FE6F4E88C1C038", "+:0:7E4C9DEAAA482E" },
	{ "pow", "+:0:279C6549CF4C24", "-:2:B1BED072018281", "+:63:FFFFFFFFFFFFFF" },
	{ "pow", "-:1:BB6D159D8428C4", "+:1:70000000000000", "-:7:1CDD6D9C7555A1" },
	{ "pow", "+:0:FFFFFFFFFFFFF8", "-:13:20000000000030", "+:1:11082B577D34EF" },
	{ "sinh", "+:0:EDE75038E8AF09", "", "+:1:111A7EDF035399" },
	{ "sinh", "-:-2:C3789B7EC87CBA", "", "-:-2:C378AE7D406B39" },
	{ "sinh", "-:2:3D0F7B7675D890", "", "-:22:886527055A5094" },
	{ "cosh", "-:0:8AE9C2FDC8D248", "", "+:1:1269F82B7DE11C" },
	{ "cosh", "+:-3:423C5968C8E6AF", "", "+:1:10000000891962" },
	{ "cosh", "-:2:3AA76741D2EFC5", "", "+:21:C4AE8088D56AD7" },
	{ "tanh", "+:-1:296A6C27847BC7", "", "+:-1:296A0FA8E581A5" },
	{ "tanh", "+:-3:BC18105C9354CC", "", "+:-3:BC18103ABA6E2C" },
	{ "tanh", "-:2:4419C38EB55E64", "", "-:0:FFFFFFFFFFFFFF" },
	{ "tanh", "+:-10:86EA0001142847", "", "+:-10:86EA0001142846" },
	{ "asinh", "-:-4:BEF49DFBB753E2", "", "-:-4:BEF49DFBA59EAD" },
	{ "asinh", "-:-1:DAAB485AA2211A", "", "-:-1:DA90B9D52AB989" },
	{ "atanh", "-:-4:3AC00F9A0829EC", "", "-:-4:3AC00F9A0931F5" },
	{ "atanh", "-:-1:2BF1FF2DB8688C", "", "-:-1:2BF26DB092C1CE" },
	{ "asinh", "+:39:496DD91AB145F7", "", "+:2:6B934397CB5886" },
	{ "asinh", "-:-30:25282D8576B55D", "", "-:-30:25282D8576B55C" },
	{ "acosh", "+:1:A93F1C62D61921", "", "+:1:30CB75F23AF764" },
	{ "acosh", "+:40:2F7A80116FC7CA", "", "+:2:6DE96B75A98E57" },
	{ "acosh", "+:1:10000001000000", "", "+:-3:5A82799984413A" },
	{ "acosh", "+:1:10FFFFFFFFFFFF", "", "+:0:5A0B762B042585" },
	{ "atanh", "+:0:FFFFFFFFFFFFFE", "", "+:2:13687A9F1AF2B1" },
	{ "atanh", "-:0:10000000000000", "", "-:0:1005588AD375AC" },
};

const Case hfp128_cases[] = {
	{ "fmod", "+:-56:542A0FE107B59365BF16308CD66B", "+:-45:D52768A6FD00961336BB59FB386B", "+:-56:542A0FE107B59365BF16308CD66B" },
	{ "fmod", "-:57:CB8D8135D0A1FDBA10A8E61A5026", "+:2:B21DECCF26C51D542D430FEF7995", "-:2:544133FBC9494C619250B05AECA2" },
	{ "fmod", "+:0:7C00E00FDCBD32EDCFE261AAEACD", "-:-2:A678A92FAF1147A93D5310C2C0EC", "+:-2:73527E78CE5FBE345EBB3A5F9DD8" },
	{ "fmod", "+:57:6699C7EE391BFC7DBEE4BC7876C3", "+:-55:C0F1782480B73EDC99566D87CAF9", "+:-55:54CC642374D7E942A22A96895718" },
	{ "remainder", "-:49:69FCDDA4B2A53241288ED7F581CE", "-:-55:9760079CB71A9ADE88FF5FE944AD", "+:-56:CFB888F803495ED81A9813DDB580" },
	{ "remainder", "-:-33:B65A56405737BEB7317A82F3DCA8", "-:-55:446C4A2E1C1BFA6B946F92B8C88C", "-:-55:1032DE0BF1A483A62CF4525A462C" },
	{ "remainder", "-:0:E0D164D4838E3E65826BF9670959", "+:0:8DC67221645B13380D7C31E2F474", "+:0:3ABB7F6E4527E80A988C6A5EDF8F" },
	{ "remainder", "-:52:E67F8D9191E0E1B0096E7C33951E", "+:-53:FA604E74177732DEB5812861DF1A", "+:-53:51A0DD5F3940511E0C69689FC0BC" },
	{ "hypot", "+:-5:7968EA70F901968E575199EE07DD", "+:41:EF701C0740E916891B4A76D5FEA9", "+:41:EF701C0740E916891B4A76D5FEA9" },
	{ "hypot", "+:-11:5C3D72339E4D4137F64CB075E745", "+:-41:AC91A5F27A57F75A0E836E4024DA", "+:-11:5C3D72339E4D4137F64CB075E745" },
	{ "hypot", "+:-11:A9BF62847C346EB6368E732DA90C", "-:-2:3BB16CFC20953476DFDC2BD34378", "+:-2:3BB16CFC20953476E0CD8649A230" },
	{ "hypot", "+:62:5D5FDDC1EFDF3B0B4AEAB99E9EA4", "-:62:5B5687B84B4C84C41333DD159088", "+:62:829E904A262C35B5AD0848850457" },
	{ "pow", "+:0:19B4664849DC232A78F354E8C800", "-:-1:2D960D8956DCDF7A028E2E1F7981", "+:1:106A21B2A7FB6DF99391537DE810" },
	{ "pow", "+:-5:1FA7F36C2DDA4E2EF559EAACF18A", "-:-1:B8084B18E8148F9DDD10C170B999", "+:1:20C3D9D57EB62D93121026346BBF" },
	{ "pow", "+:0:D5A3786A0AEE22AB9A451573B051", "-:2:94804B04F20D8602C7AAD6B07BE8", "+:10:6BFA9EDE96C671B9ED0BFBC43B32" },
	{ "pow", "-:1:2F9F0C141CDD97DDC218792A85FE", "+:1:7000000000000000000000000000", "-:3:815087C764064D98A9F621C48E5A" },
	{ "pow", "+:0:FFFFFFFFFFFFFFFFFFFFFFFFFFF8", "-:27:2000000000000000000000000030", "+:1:11082B577D34ED7D5B1A019E225E" },
	{ "sinh", "+:1:936B7D529FC7BA01EBA0780B7ACE", "", "+:4:13990A35972D4F2E895D9E764B39" },
	{ "sinh", "+:-2:1E311C58326255CAE7492846411E", "", "+:-2:1E311C6A1D43CB1301BC2E141CDC" },
	{ "sinh", "+:2:419B05CDE53F518AD043B12A65BC", "", "+:24:322C0BF457B649B7132F2D8B7460" },
	{ "cosh", "+:0:54C8361F2D7F3019B790CF387050", "", "+:1:10E2AF840DEFC430E49C6E978CFE" },
	{ "cosh", "+:-3:88B2D14AF8D0D2B287299D24B6E9", "", "+:1:1000000247F3DA48DDF1F4B1E71D" },
	{ "cosh", "-:2:897720AEA3E3A0E0DFA614C1124C", "", "+:50:27F6598283BB0BC475D323A75F9C" },
	{ "tanh", "-:1:6F1BAB6C2AEB3BA4D29758B701B7", "", "-:0:FFFFE0CECC0DA196BDB3EA44AA2B" },
	{ "tanh", "-:-2:54750B27A0BABAC5EF149628B7FC", "", "-:-2:54750817354238C1208948450938" },
	{ "tanh", "+:2:FD54F14926624D28CF5D930665CE", "", "+:0:FFFFFFFFFFFFFFFFFFFFFFFFFFFF" },
	{ "tanh", "+:-15:DDCB948A8788BE30583EF9EFF626", "", "+:-15:DDCB948A8788BE30583EF9EFF625" },
	{ "asinh", "+:-7:B6CF16ABDCA3D7EA8C60B035C7AA", "", "+:-7:B6CF16ABDCA3D7DB02F60F0BAEB1" },
	{ "asinh", "+:-1:79D0D1E0AF8A225D53D717CC7701", "", "+:-1:79CC3980ABD4A74A351751142B7B" },
	{ "atanh", "+:-3:C6714AB534B99B23A385330399E9", "", "+:-3:C6714ADCF3EE0CC504DB5F1376A5" },
	{ "atanh", "+:0:DDE34DE88D32D83452007CF6DBB9", "", "+:1:151E27C11B22B4107B439B6C74A2" },
	{ "asinh", "+:40:40F3878CEF0116AE7D29303EE117", "", "+:2:6E39A3D5F3CD579538B599144074" },
	{ "asinh", "+:-39:A18430D05FF18876F9B0A67BDE87", "", "+:-39:A18430D05FF18876F9B0A67BDE86" },
	{ "acosh", "+:2:5EB9064F87F860C4AC79942E51F8", "", "+:1:53E7B9A9CC61F9734AF6DCC81F1D" },
	{ "acosh", "+:47:19E584278B34C9E3BA78DA1E9A01", "", "+:2:80B6B847053319326B7C6872E7D6" },
	{ "acosh", "+:1:1000000000000010000000000000", "", "+:-6:16A09E667F3BCC8EA877D3567F02" },
	{ "acosh", "+:1:10FFFFFFFFFFFFFFFFFFFFFFFFFF", "", "+:0:5A0B762B0425B282FE4C0CE4A5E2" },
	{ "atanh", "+:0:FFFFFFFFFFFFFFFFFFFFFFFFFFFE", "", "+:2:26D0F53E35E5629D9429CF4940DD" },
	{ "atanh", "-:0:1000000000000000000000000000", "", "-:0:1005588AD375ACDCB1312A563C68" },
};

// the hfloat sign:exponent:fraction, built exactly
template<typename Hfloat>
Hfloat make(const std::string& text) {
	const std::size_t c1 = text.find(':');
	const std::size_t c2 = text.find(':', c1 + 1);
	const bool negative = text[0] == '-';
	const int e = std::atoi(text.substr(c1 + 1, c2 - c1 - 1).c_str());
	const std::string digits = text.substr(c2 + 1);
	typename Hfloat::frac_t f;
	for (std::size_t i = 0; i < digits.size(); ++i) {
		const char ch = digits[digits.size() - 1 - i];
		const unsigned d = (ch <= '9') ? static_cast<unsigned>(ch - '0') : static_cast<unsigned>(ch - 'A' + 10);
		for (unsigned b = 0; b < 4; ++b) if ((d >> b) & 1u) f.set(static_cast<unsigned>(4 * i + b));
	}
	Hfloat r;
	r.assign_truncated(negative, f, 4 * e - static_cast<int>(Hfloat::fbits));
	return r;
}

// an hfloat as sign:exponent:fraction
template<typename Hfloat>
std::string text_of(const Hfloat& x) {
	bool s{ false };
	int e{ 0 };
	typename Hfloat::frac_t f;
	x.decode(s, e, f);
	std::string digits;
	for (unsigned i = Hfloat::ndigits; i-- > 0;) {
		unsigned d = 0;
		for (unsigned b = 4; b-- > 0;) d = 2 * d + (f.test(4 * i + b) ? 1u : 0u);
		digits += "0123456789ABCDEF"[d];
	}
	return std::string(s ? "-" : "+") + ":" + std::to_string(e) + ":" + digits;
}

template<typename Hfloat>
Hfloat evaluate(const std::string& fn, const Hfloat& x, const Hfloat& y) {
	if (fn == "fmod")      return fmod(x, y);
	if (fn == "remainder") return remainder(x, y);
	if (fn == "hypot")     return hypot(x, y);
	if (fn == "pow")       return pow(x, y);
	if (fn == "sinh")      return sinh(x);
	if (fn == "cosh")      return cosh(x);
	if (fn == "tanh")      return tanh(x);
	if (fn == "asinh")     return asinh(x);
	if (fn == "acosh")     return acosh(x);
	return atanh(x);
}

// every result is the exact value truncated to ndigits hex digits, bit for bit
template<typename Hfloat, std::size_t N>
int VerifyTruncation(bool reportTestCases, const Case (&cases)[N]) {
	int fails = 0;
	for (const Case& c : cases) {
		const bool binary = (std::string(c.y).size() > 0);
		const Hfloat x = make<Hfloat>(c.x);
		const Hfloat y = binary ? make<Hfloat>(c.y) : Hfloat(0);
		if (text_of(x) != c.x || (binary && text_of(y) != c.y)) {
			++fails;
			if (reportTestCases) std::cerr << "FAIL: " << type_tag(x) << " argument " << c.x << ' ' << c.y << " was not built exactly\n";
			continue;
		}
		const std::string r = text_of(evaluate(c.fn, x, y));
		if (r != c.expected) {
			++fails;
			if (reportTestCases) std::cerr << "FAIL: " << type_tag(x) << ' ' << c.fn << '(' << c.x << (binary ? ", " : "") << c.y << ") = " << r << ", expected " << c.expected << '\n';
		}
	}
	return fails;
}

// the golden values through the engine's second evaluation alone, which otherwise runs only for a
// result the first cannot decide: its wider fixed-point products must fit the engine integer (#2204)
template<typename Hfloat, std::size_t N>
int VerifySecondPass(bool reportTestCases, const Case (&cases)[N]) {
	hfloat_kernel::ziv_last_pass_only = true;
	const int fails = VerifyTruncation<Hfloat>(reportTestCases, cases);
	hfloat_kernel::ziv_last_pass_only = false;
	return fails;
}

// Exact results are produced exactly.  A Ziv test on an approximation could never decide a value
// on a hex-digit boundary, so pow forms every dyadic power in integers, and fmod, remainder and
// hypot are exact or one integer square root.
template<typename Hfloat>
int VerifyExactCases(bool reportTestCases) {
	int fails = 0;
	auto check = [&](const Hfloat& got, const Hfloat& expected, const char* what) {
		if (!(got == expected)) {
			++fails;
			if (reportTestCases) std::cerr << "FAIL: " << type_tag(got) << ' ' << what << " = " << got << ", expected " << expected << '\n';
		}
	};
	const Hfloat two(2), three(3), half(0.5);
	check(pow(two, Hfloat(10)), Hfloat(1024), "pow(2, 10)");
	check(pow(two, Hfloat(-3)), Hfloat(0.125), "pow(2, -3)");
	check(pow(Hfloat(16), Hfloat(0.75)), Hfloat(8), "pow(16, 0.75)");
	check(pow(Hfloat(2.25), half), Hfloat(1.5), "pow(2.25, 0.5)");
	check(pow(Hfloat(0.25), Hfloat(-1.5)), Hfloat(8), "pow(0.25, -1.5)");
	check(pow(Hfloat(9), Hfloat(2.5)), Hfloat(243), "pow(9, 2.5)");
	check(pow(Hfloat(81), Hfloat(0.25)), three, "pow(81, 0.25)");
	check(pow(Hfloat(4), Hfloat(-0.5)), half, "pow(4, -0.5)");
	check(pow(Hfloat(-2), three), Hfloat(-8), "pow(-2, 3)");
	check(pow(Hfloat(-2), Hfloat(4)), Hfloat(16), "pow(-2, 4)");
	check(pow(Hfloat(-1.5), two), Hfloat(2.25), "pow(-1.5, 2)");
	check(pow(three, 4), Hfloat(81), "pow(3, int 4)");
	check(pow(Hfloat(-3), 3), Hfloat(-27), "pow(-3, int 3)");
	check(pow(two, -2), Hfloat(0.25), "pow(2, int -2)");
	check(pow(Hfloat(6.25), 0.5), Hfloat(2.5), "pow(6.25, double 0.5)");
	check(pow(Hfloat(8), 1.0 / 3.0 * 3.0), Hfloat(8), "pow(8, double 1)");
	check(hypot(three, Hfloat(4)), Hfloat(5), "hypot(3, 4)");
	check(hypot(Hfloat(-5), Hfloat(12)), Hfloat(13), "hypot(-5, 12)");
	check(hypot(Hfloat(0), Hfloat(-7)), Hfloat(7), "hypot(0, -7)");
	check(fmod(Hfloat(10), three), Hfloat(1), "fmod(10, 3)");
	check(fmod(Hfloat(-10), three), Hfloat(-1), "fmod(-10, 3)");
	check(fmod(Hfloat(5.5), Hfloat(-2)), Hfloat(1.5), "fmod(5.5, -2)");
	check(remainder(Hfloat(10), three), Hfloat(1), "remainder(10, 3)");
	check(remainder(Hfloat(11), three), Hfloat(-1), "remainder(11, 3)");
	check(remainder(Hfloat(5), two), Hfloat(1), "remainder(5, 2), a tie to even 2");
	check(remainder(Hfloat(7), two), Hfloat(-1), "remainder(7, 2), a tie to even 4");
	check(remainder(Hfloat(-7), two), Hfloat(1), "remainder(-7, 2)");
	// 16^50 mod 3 = 1: an exponent gap of 200 bits, reduced by 2^g mod 3
	check(fmod(pow(Hfloat(16), 50), three), Hfloat(1), "fmod(16^50, 3)");
	check(remainder(pow(Hfloat(16), 50), three), Hfloat(1), "remainder(16^50, 3)");
	check(sinh(Hfloat(0)), Hfloat(0), "sinh(0)");
	check(cosh(Hfloat(0)), Hfloat(1), "cosh(0)");
	check(tanh(Hfloat(0)), Hfloat(0), "tanh(0)");
	check(asinh(Hfloat(0)), Hfloat(0), "asinh(0)");
	check(acosh(Hfloat(1)), Hfloat(0), "acosh(1)");
	check(atanh(Hfloat(0)), Hfloat(0), "atanh(0)");
	return fails;
}

// HFP has no NaN or infinity: the domain errors return zero with EDOM, the poles and overflows
// saturate with ERANGE, and underflows are zero with ERANGE, the values the conversion of the
// double results gave before
template<typename Hfloat>
int VerifySpecialValues(bool reportTestCases) {
	int fails = 0;
	auto check = [&](bool ok, const char* what) {
		if (!ok) {
			++fails;
			if (reportTestCases) std::cerr << "FAIL: " << type_tag(Hfloat()) << ' ' << what << '\n';
		}
	};
	const Hfloat zero(0), one(1), two(2), maxpos(SpecificValue::maxpos), maxneg(SpecificValue::maxneg);
	const Hfloat below_one = nextafter(one, zero);
	errno = 0; check(fmod(two, zero) == zero && errno == EDOM, "fmod(2, 0) is not 0 with EDOM");
	errno = 0; check(remainder(two, zero) == zero && errno == EDOM, "remainder(2, 0) is not 0 with EDOM");
	errno = 0; check(fmod(zero, two) == zero && errno == 0, "fmod(0, 2) is not 0");
	errno = 0; check(pow(Hfloat(-2), Hfloat(0.5)) == zero && errno == EDOM, "pow(-2, 0.5) is not 0 with EDOM");
	errno = 0; check(pow(zero, Hfloat(-1)) == maxpos && errno == ERANGE, "pow(0, -1) is not maxpos with ERANGE");
	errno = 0; check(pow(zero, two) == zero && errno == 0, "pow(0, 2) is not 0");
	check(pow(zero, zero) == one && pow(Hfloat(-3), zero) == one, "pow(x, 0) is not 1");
	check(pow(one, Hfloat(-12345)) == one && pow(one, Hfloat(0.3)) == one, "pow(1, y) is not 1");
	check(pow(Hfloat(-1), Hfloat(7)) == -one && pow(Hfloat(-1), Hfloat(8)) == one, "pow(-1, n) is not +-1");
	errno = 0; check(pow(two, Hfloat(1000)) == maxpos && errno == ERANGE, "pow(2, 1000) is not maxpos with ERANGE");
	errno = 0; check(pow(Hfloat(-2), Hfloat(1001)) == maxneg && errno == ERANGE, "pow(-2, 1001) is not maxneg with ERANGE");
	errno = 0; check(pow(two, Hfloat(-1000)) == zero && errno == ERANGE, "pow(2, -1000) is not 0 with ERANGE");
	errno = 0; check(pow(Hfloat(3), Hfloat(1000)) == maxpos && errno == ERANGE, "pow(3, 1000) is not maxpos with ERANGE");
	errno = 0; check(pow(Hfloat(0.3), Hfloat(1000)) == zero && errno == ERANGE, "pow(0.3, 1000) is not 0 with ERANGE");
	errno = 0; check(pow(two, std::numeric_limits<double>::quiet_NaN()) == zero && errno == EDOM, "pow(2, NaN) is not 0 with EDOM");
	errno = 0; check(pow(two, std::numeric_limits<double>::infinity()) == maxpos && errno == ERANGE, "pow(2, inf) is not maxpos with ERANGE");
	check(pow(Hfloat(0.5), std::numeric_limits<double>::infinity()) == zero, "pow(0.5, inf) is not 0");
	check(pow(Hfloat(-1), -std::numeric_limits<double>::infinity()) == one, "pow(-1, -inf) is not 1");
	errno = 0; check(acosh(Hfloat(0.5)) == zero && errno == EDOM, "acosh(0.5) is not 0 with EDOM");
	errno = 0; check(acosh(Hfloat(-2)) == zero && errno == EDOM, "acosh(-2) is not 0 with EDOM");
	errno = 0; check(atanh(two) == zero && errno == EDOM, "atanh(2) is not 0 with EDOM");
	errno = 0; check(atanh(one) == maxpos && errno == ERANGE, "atanh(1) is not maxpos with ERANGE");
	errno = 0; check(atanh(-one) == maxneg && errno == ERANGE, "atanh(-1) is not maxneg with ERANGE");
	errno = 0; check(sinh(Hfloat(1000)) == maxpos && errno == ERANGE, "sinh(1000) is not maxpos with ERANGE");
	errno = 0; check(sinh(Hfloat(-1000)) == maxneg && errno == ERANGE, "sinh(-1000) is not maxneg with ERANGE");
	errno = 0; check(cosh(Hfloat(-1000)) == maxpos && errno == ERANGE, "cosh(-1000) is not maxpos with ERANGE");
	errno = 0; check(sinh(Hfloat(176)) == maxpos && errno == ERANGE, "sinh(176) = e^176 / 2 > 16^63 is not maxpos with ERANGE");
	errno = 0;
	const Hfloat s174 = sinh(Hfloat(174));                           // e^174 / 2 ~= 2^250.0, in [16^62, 16^63)
	check(!(s174 < pow(Hfloat(16), 62)) && s174 < maxpos && errno == 0, "sinh(174) is not in [16^62, maxpos) without ERANGE");
	errno = 0; check(tanh(Hfloat(1000)) == below_one && tanh(Hfloat(-1000)) == -below_one && errno == 0, "tanh(+-1000) is not +-(1 - unit)");
	// past 0.35 (fbits + 8), 1 - tanh|x| is below a unit of the hfloat just below 1 (hfp32 tanh(19)
	// once reached the untested second evaluation)
	const Hfloat tsat(static_cast<int>((Hfloat::fbits + 8) * 7 / 20 + 1));
	check(tanh(tsat) == below_one && tanh(-tsat) == -below_one, "tanh at the saturation threshold is not +-(1 - unit)");
	// arguments so small that the result lies within a unit of x
	const Hfloat tiny = make<Hfloat>("+:" + std::to_string(1 - static_cast<int>(Hfloat::ndigits)) + ":1" + std::string(Hfloat::ndigits - 1, '0'));   // 2^-fbits
	check(sinh(tiny) == tiny && sinh(-tiny) == -tiny, "sinh(+-tiny) is not +-tiny");
	check(atanh(tiny) == tiny && atanh(-tiny) == -tiny, "atanh(+-tiny) is not +-tiny");
	check(tanh(tiny) == nextafter(tiny, zero) && tanh(-tiny) == nextafter(-tiny, zero), "tanh(+-tiny) is not next to +-tiny toward 0");
	check(asinh(tiny) == nextafter(tiny, zero) && asinh(-tiny) == nextafter(-tiny, zero), "asinh(+-tiny) is not next to +-tiny toward 0");
	check(cosh(tiny) == one && cosh(-tiny) == one, "cosh(+-tiny) is not 1");
	return fails;
}

// past hfp128: a 40-digit fraction and a 12-bit exponent use the same kernels
int VerifyWideFormats(bool reportTestCases) {
	int fails = 0;
	using H40 = hfloat<40, 7, std::uint32_t>;
	auto check = [&](const H40& got, const char* expected, const char* what) {
		if (text_of(got) != expected) {
			++fails;
			if (reportTestCases) std::cerr << "FAIL: hfloat<40> " << what << " = " << text_of(got) << ", expected " << expected << '\n';
		}
	};
	const H40 one(1), half(0.5), third = make<H40>("+:0:5555555555555555555555555555555555555555");
	check(sinh(one), "+:1:12CD9FC44EB9825A80249487F064FFD5CC427883", "sinh(1)");
	check(cosh(one), "+:1:18B07551D9F5504C2BD28100196A4F66A9EBF8DD", "cosh(1)");
	check(tanh(half), "+:0:764D4F5D5A2BCD944A3B887196C234E9F32657A0", "tanh(1/2)");
	check(asinh(one), "+:0:E1A1B30BCEA13660D8F99E8DD2518A53CD3BA807", "asinh(1)");
	check(atanh(half), "+:0:8C9F53D5681854BB520CC6AA829DBE5ADF0A216C", "atanh(1/2)");
	check(acosh(H40(2)), "+:1:151242719804349BE684BD0188D52CECCA6FE0B5", "acosh(2)");
	check(pow(H40(3), third), "+:1:17137449123EF65CDDE7F16C56E3267C0A1894C2", "pow(3, 0.555...5 hex)");
	check(pow(H40(2.5), third), "+:1:15B7209557B0ED8EB3F368A1A29910BB1343267C", "pow(2.5, 0.555...5 hex)");
	using H12 = hfloat<6, 12, std::uint32_t>;                        // 16^-2048 .. 16^2047
	if (!(pow(H12(2), H12(4000)) == make<H12>("+:1001:100000")) || !(fmod(pow(H12(16), 2000), H12(3)) == H12(1))) {
		++fails;
		if (reportTestCases) std::cerr << "FAIL: hfloat<6,12> pow(2, 4000) = " << text_of(pow(H12(2), H12(4000))) << " or fmod(16^2000, 3) = " << fmod(pow(H12(16), 2000), H12(3)) << '\n';
	}
	if (!(hypot(make<H12>("+:2000:300000"), make<H12>("+:2000:400000")) == make<H12>("+:2000:500000"))) {
		++fails;
		if (reportTestCases) std::cerr << "FAIL: hfloat<6,12> hypot(3, 4) 16^1994 = " << text_of(hypot(make<H12>("+:2000:300000"), make<H12>("+:2000:400000"))) << '\n';
	}
	return fails;
}

// The review of #2175: encodings and formats the random tables do not reach
int VerifyReviewEdges(bool reportTestCases) {
	int fails = 0;
	auto check = [&](bool ok, const char* what) {
		if (!ok) {
			++fails;
			if (reportTestCases) std::cerr << "FAIL: " << what << '\n';
		}
	};
	// an unnormalized 1, 0x010000 16^2: isone() read the raw encoding, so atanh took it for an inner
	// point and indexed its log table with log(0), and pow(x, NaN) and pow(x, inf) missed the unit base
	hfp32 nc1;
	nc1.setbits(0x42010000ull);
	check(nc1.isone(), "hfp32 0x42010000 (1 unnormalized) is not isone()");
	errno = 0; check(atanh(nc1) == hfp32(SpecificValue::maxpos) && errno == ERANGE, "hfp32 atanh(unnormalized 1) is not maxpos with ERANGE");
	errno = 0; check(atanh(-nc1) == hfp32(SpecificValue::maxneg) && errno == ERANGE, "hfp32 atanh(-unnormalized 1) is not maxneg with ERANGE");
	errno = 0; check(pow(nc1, std::numeric_limits<double>::quiet_NaN()) == hfp32(1) && errno == 0, "hfp32 pow(unnormalized 1, NaN) is not 1");
	errno = 0; check(pow(nc1, std::numeric_limits<double>::infinity()) == hfp32(1) && errno == 0, "hfp32 pow(unnormalized 1, inf) is not 1");
	check(pow(nc1, hfp32(7.5)) == hfp32(1) && acosh(nc1) == hfp32(0), "hfp32 pow(unnormalized 1, 7.5) or acosh(unnormalized 1) is wrong");
	// a zero with its sign bit set is a zero, not a negative base
	hfp32 nz;
	nz.setbits(0x80000000ull);
	errno = 0; check(pow(nz, hfp32(0.5)).iszero() && errno == 0, "hfp32 pow(-0, 0.5) is not 0 without EDOM");
	errno = 0; check(pow(nz, hfp32(-1)) == hfp32(SpecificValue::maxpos) && errno == ERANGE, "hfp32 pow(-0, -1) is not the pole");
	check(hypot(nz, nz).iszero() && !hypot(nz, nz).isneg(), "hfp32 hypot(-0, -0) is not +0");
	// hypot past 16^emax saturates with ERANGE; between maxpos and 16^emax it truncates to maxpos
	errno = 0; check(hypot(hfp64(SpecificValue::maxpos), hfp64(SpecificValue::maxpos)) == hfp64(SpecificValue::maxpos) && errno == ERANGE, "hfp64 hypot(maxpos, maxpos) is not maxpos with ERANGE");
	errno = 0; check(hypot(hfp64(SpecificValue::maxpos), hfp64(1)) == hfp64(SpecificValue::maxpos) && errno == 0, "hfp64 hypot(maxpos, 1) is not maxpos without an error");
	// hfloat<14,2> ends below 16: tanh's cutoff 23 saturated to maxpos, and tanh(maxpos) returned the
	// hfloat just below 1, but 1 - tanh(16) ~= 2.5e-14 is far above that unit (2^-56)
	using H142 = hfloat<14, 2, std::uint32_t>;
	check(text_of(tanh(H142(SpecificValue::maxpos))) == "+:0:FFFFFFFFFFF8DE", "hfloat<14,2> tanh(maxpos) is not 0.FFFFFFFFFFF8DE");
	// hfloat<2,1> ends below 1 (maxpos = 255/256): Hfloat(1) saturated, and acosh(maxpos) passed the
	// domain check into a negative radicand
	using H21 = hfloat<2, 1, std::uint32_t>;
	errno = 0; check(acosh(H21(SpecificValue::maxpos)) == H21(0) && errno == EDOM, "hfloat<2,1> acosh(maxpos < 1) is not 0 with EDOM");
	// hfloat<28,24>: an exact power's scale reaches 2^31, past int; it wrapped, so an overflow returned
	// zero and an underflow maxpos
	using H24 = hfloat<28, 24, std::uint32_t>;
	const H24 big = make<H24>("+:8388000:3000000000000000000000000000");
	const H24 small = make<H24>("+:-8388000:3000000000000000000000000000");
	errno = 0; check(pow(big, 65) == H24(SpecificValue::maxpos) && errno == ERANGE, "hfloat<28,24> pow(3 16^8387999, 65) is not maxpos with ERANGE");
	errno = 0; check(pow(small, 65) == H24(0) && errno == ERANGE, "hfloat<28,24> pow(3 16^-8388001, 65) is not 0 with ERANGE");
	// hfloat<6,29> (#2192): minpos = 2^-(2^30 + 4), so minpos^2 = 2^-(2^31 + 8). The power-of-two path
	// let that scale past its margin and narrowed it to int, which wrapped to maxpos
	using H29 = hfloat<6, 29, std::uint32_t>;
	const H29 minpos29(SpecificValue::minpos), maxpos29(SpecificValue::maxpos);
	errno = 0; check(pow(minpos29, H29(2)) == H29(0) && errno == ERANGE, "hfloat<6,29> pow(minpos, 2) is not 0 with ERANGE");
	errno = 0; check(pow(minpos29, 2) == H29(0) && errno == ERANGE, "hfloat<6,29> pow(minpos, int 2) is not 0 with ERANGE");
	errno = 0; check(pow(minpos29, H29(-2)) == maxpos29 && errno == ERANGE, "hfloat<6,29> pow(minpos, -2) is not maxpos with ERANGE");
	errno = 0; check(pow(minpos29, H29(0.5)) * pow(minpos29, H29(0.5)) == minpos29 && errno == 0, "hfloat<6,29> pow(minpos, 0.5)^2 is not minpos");
	// the top bits of maxpos and minpos are 2^32 apart: their difference overflowed int (UBSan, #2204)
	errno = 0; check(hypot(maxpos29, minpos29) == maxpos29 && errno == 0, "hfloat<6,29> hypot(maxpos, minpos) is not maxpos");
	errno = 0; check(hypot(minpos29, maxpos29) == maxpos29 && errno == 0, "hfloat<6,29> hypot(minpos, maxpos) is not maxpos");
	return fails;
}

// A format whose range ends below 1 (es = 1: hfloat<2,1> maxpos is 0.99609375): a result of 1 or
// more lies past maxpos, so it saturates to maxpos with ERANGE, the convention hfloat<1,1> follows in
// error_and_gamma.cpp; a result in (maxpos, 1) truncates to maxpos, in range. The shortcuts returned
// Hfloat(1), which saturated without ERANGE, and cos stepped one unit below it, to 0.9921875 (#2204).
// Every canonical encoding: zero and the normalized values.
int VerifyRangeBelowOne(bool reportTestCases) {
	using H = hfloat<2, 1, std::uint32_t>;
	const H maxpos(SpecificValue::maxpos), maxneg(SpecificValue::maxneg);
	int fails = 0, canonical = 0;
	auto check = [&](bool ok, const char* fn, const H& x, const H& r, int err) {
		if (ok) return;
		++fails;
		if (reportTestCases) std::cerr << "FAIL: hfloat<2,1> " << fn << '(' << text_of(x) << ") = " << text_of(r) << " errno " << err << '\n';
	};
	for (std::uint64_t bits = 0; bits < (1ull << H::nbits); ++bits) {
		H x;
		x.setbits(bits);
		const std::string t = text_of(x);
		const bool zero = (bits == 0);
		if (!zero && (x.iszero() || t[t.rfind(':') + 1] == '0')) continue;   // not canonical
		++canonical;
		const double v = double(x);
		H r;
		// a result in [1/16, 1) truncated to two hex digits: at most a unit of 2^-8 below the exact value
		auto truncated = [](double exact, const H& res) { return double(res) <= exact && exact - double(res) < 1.0 / 256.0; };
		errno = 0; r = cos(x);
		if (v == 0.0) check(r == maxpos && errno == ERANGE, "cos", x, r, errno);
		else check(errno == 0 && truncated(std::cos(v), r), "cos", x, r, errno);
		errno = 0; r = exp(x);
		if (v >= 0.0) check(r == maxpos && errno == ERANGE, "exp", x, r, errno);
		else check(errno == 0 && truncated(std::exp(v), r), "exp", x, r, errno);
		errno = 0; r = cosh(x); check(r == maxpos && errno == ERANGE, "cosh", x, r, errno);
		errno = 0; r = pow(x, H(0)); check(r == maxpos && errno == ERANGE, "pow(x, 0)", x, r, errno);
		errno = 0; r = pow(x, 0); check(r == maxpos && errno == ERANGE, "pow(x, int 0)", x, r, errno);
		errno = 0; r = pow(x, 0.0); check(r == maxpos && errno == ERANGE, "pow(x, 0.0)", x, r, errno);
		int k{ 0 };
		if (v > 0.0 && std::frexp(v, &k) == 0.5) {   // 2^(k-1), k - 1 <= -1: past -maxpos
			errno = 0; r = log2(x); check(r == maxneg && errno == ERANGE, "log2", x, r, errno);
		}
	}
	if (canonical != 961) {   // 2 signs * 2 exponents * 240 normalized fractions, and zero
		++fails;
		if (reportTestCases) std::cerr << "FAIL: hfloat<2,1> has " << canonical << " canonical encodings, expected 961\n";
	}
	// hfloat<14,1>: maxpos = 1 - 2^-56 rounds to 1.0 in double, and the test that went through double
	// took the saturated 1 for a representable one: cos(0) and exp(0) were maxpos without ERANGE (#2204)
	{
		using W = hfloat<14, 1, std::uint32_t>;
		const W wmax(SpecificValue::maxpos);
		W r;
		errno = 0; r = cos(W(0));
		if (!(r == wmax && errno == ERANGE)) { ++fails; if (reportTestCases) std::cerr << "FAIL: hfloat<14,1> cos(0) = " << text_of(r) << " errno " << errno << ", expected maxpos with ERANGE\n"; }
		errno = 0; r = exp(W(0));
		if (!(r == wmax && errno == ERANGE)) { ++fails; if (reportTestCases) std::cerr << "FAIL: hfloat<14,1> exp(0) = " << text_of(r) << " errno " << errno << ", expected maxpos with ERANGE\n"; }
		// log2(0.5) = -1 lies past -maxpos: the range test went through double, where maxpos is 1.0
		const W wmaxneg(SpecificValue::maxneg);
		errno = 0; r = log2(W(0.5));
		if (!(r == wmaxneg && errno == ERANGE)) { ++fails; if (reportTestCases) std::cerr << "FAIL: hfloat<14,1> log2(0.5) = " << text_of(r) << " errno " << errno << ", expected maxneg with ERANGE\n"; }
	}
	// an in-range integer the significand cannot hold is rounded, not a range error: hfloat<1,7>
	// log2(2^17) = 17 is 16 in one hex digit (#2204)
	{
		using N = hfloat<1, 7, std::uint32_t>;
		errno = 0;
		const N r = log2(N(131072));
		if (!(r == N(17) && errno == 0)) { ++fails; if (reportTestCases) std::cerr << "FAIL: hfloat<1,7> log2(2^17) = " << text_of(r) << " errno " << errno << ", expected " << text_of(N(17)) << " in range\n"; }
	}
	return fails;
}

// An argument below the smallest normal (an unnormalized encoding: HFP has no subnormals) is flushed
// to zero with ERANGE, as arithmetic flushes it. sinh, tan, asin, atanh, expm1, log1p and hypot passed
// it through unchanged, while sin, tanh, atan and asinh flushed it (#2204).
int VerifyBelowMinpos(bool reportTestCases) {
	using H = hfloat<6, 7, std::uint32_t>;
	H tiny, ntiny;
	tiny.setbits(1);                                    // 16^-70, below minpos 16^-65
	ntiny.setbits((1ull << (H::nbits - 1)) | 1ull);
	int fails = 0;
	auto check = [&](const H& r, const char* fn) {
		const int err = errno;
		if (r.iszero() && err == ERANGE) return;
		++fails;
		if (reportTestCases) std::cerr << "FAIL: hfloat<6,7> " << fn << "(below minpos) = " << text_of(r) << " errno " << err << ", expected 0 with ERANGE\n";
	};
	errno = 0; check(sin(tiny), "sin");
	errno = 0; check(tan(tiny), "tan");
	errno = 0; check(asin(tiny), "asin");
	errno = 0; check(atan(tiny), "atan");
	errno = 0; check(sinh(tiny), "sinh");
	errno = 0; check(tanh(tiny), "tanh");
	errno = 0; check(asinh(tiny), "asinh");
	errno = 0; check(atanh(tiny), "atanh");
	errno = 0; check(expm1(tiny), "expm1");
	errno = 0; check(log1p(ntiny), "log1p");
	errno = 0; check(hypot(H(0), tiny), "hypot(0, y)");
	errno = 0; check(hypot(tiny, H(0)), "hypot(x, 0)");
	return fails;
}

}  // anonymous namespace

// Regression testing guards: typically set by the cmake configuration, but MANUAL_TESTING is an override
#define MANUAL_TESTING 0
// REGRESSION_LEVEL_OVERRIDE is set by the cmake file to drive a specific regression intensity
// It is the responsibility of the regression test to organize the tests in a quartile progression.
//#undef REGRESSION_LEVEL_OVERRIDE
#ifndef REGRESSION_LEVEL_OVERRIDE
#undef REGRESSION_LEVEL_1
#undef REGRESSION_LEVEL_2
#undef REGRESSION_LEVEL_3
#undef REGRESSION_LEVEL_4
#define REGRESSION_LEVEL_1 1
#define REGRESSION_LEVEL_2 1
#define REGRESSION_LEVEL_3 1
#define REGRESSION_LEVEL_4 1
#endif

int main()
try {
	using namespace sw::universal;

	std::string test_suite  = "hfloat pow, hypot, fmod and hyperbolic functions, hex-native and truncated (#2175)";
	std::string test_tag    = "pow/hypot/fmod/hyperbolic";
	bool reportTestCases    = true;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING

	nrOfFailedTestCases += ReportTestResult(VerifyTruncation<hfp128>(reportTestCases, hfp128_cases), "hfp128", test_tag);

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;   // ignore failures
#else

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifyTruncation<hfp32>(reportTestCases, hfp32_cases), "hfp32", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyTruncation<hfp64>(reportTestCases, hfp64_cases), "hfp64", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyTruncation<hfp128>(reportTestCases, hfp128_cases), "hfp128", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifySecondPass<hfp32>(reportTestCases, hfp32_cases), "hfp32 second pass", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifySecondPass<hfp64>(reportTestCases, hfp64_cases), "hfp64 second pass", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifySecondPass<hfp128>(reportTestCases, hfp128_cases), "hfp128 second pass", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyExactCases<hfp32>(reportTestCases), "hfp32 exact cases", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyExactCases<hfp64>(reportTestCases), "hfp64 exact cases", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyExactCases<hfp128>(reportTestCases), "hfp128 exact cases", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifySpecialValues<hfp32>(reportTestCases), "hfp32 special values", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifySpecialValues<hfp64>(reportTestCases), "hfp64 special values", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifySpecialValues<hfp128>(reportTestCases), "hfp128 special values", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyWideFormats(reportTestCases), "hfloat<40,7> and hfloat<6,12>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyReviewEdges(reportTestCases), "review edges", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyRangeBelowOne(reportTestCases), "hfloat<2,1> results past maxpos", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyBelowMinpos(reportTestCases), "hfloat<6,7> arguments below minpos", test_tag);
#endif

#if REGRESSION_LEVEL_2
#endif

#if REGRESSION_LEVEL_3
#endif

#if REGRESSION_LEVEL_4
#endif

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return (nrOfFailedTestCases > 0 ? EXIT_FAILURE : EXIT_SUCCESS);
#endif  // MANUAL_TESTING
}
catch (char const* msg) {
	std::cerr << "Caught ad-hoc exception: " << msg << std::endl;
	return EXIT_FAILURE;
}
catch (const sw::universal::universal_arithmetic_exception& err) {
	std::cerr << "Caught unexpected universal arithmetic exception : " << err.what() << std::endl;
	return EXIT_FAILURE;
}
catch (const sw::universal::universal_internal_exception& err) {
	std::cerr << "Caught unexpected universal internal exception: " << err.what() << std::endl;
	return EXIT_FAILURE;
}
catch (const std::runtime_error& err) {
	std::cerr << "Caught runtime exception: " << err.what() << std::endl;
	return EXIT_FAILURE;
}
catch (...) {
	std::cerr << "Caught unknown exception" << std::endl;
	return EXIT_FAILURE;
}
