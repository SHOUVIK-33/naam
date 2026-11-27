// ============================================================================
//  inorganic_nomenclature.cpp
//  Inorganic chemical nomenclature engine  (C++17, single file, no dependencies)
//
//  Input : any inorganic formula as text   e.g. H2SO4, Fe2(SO4)3, CuSO4.5H2O,
//          N2O4, Ca(OH)2, KMnO4, HClO, H2O2, (NH4)2SO4, H₂O (unicode subscripts)
//  Output: the chemical name, the cation / anion names, the oxidation states
//          and the rule-by-rule working.
//
//  Naming rules implemented
//  ------------------------
//  A. BINARY (HYDRA) ACID :  H + non-metal, no oxygen
//        hydro + <root> + ic acid        HCl -> hydrochloric acid
//                                        H2S -> hydrosulfuric acid
//  B. OXO-ACID            :  H + O + central atom (non-metal OR metal)
//        oxidation state of the central atom is computed first, then:
//          highest / "-ic" state          ->  <root>ic acid   (H2SO4 sulfuric)
//          lower state                    ->  <root>ous acid  (H2SO3 sulfurous)
//          one more O than the -ic acid   ->  per<root>ic acid (HClO4 perchloric)
//          one less O than the -ous acid  ->  hypo<root>ous acid (HClO hypochlorous)
//  C. IONIC COMPOUND      :  metal / ammonium cation + anion
//        cation name  (+ Stock roman numeral when the metal is variable)
//        anion name   (-ide, -ite, -ate, per- -ate, hypo- -ite, or a named
//                      polyatomic ion such as sulfate / permanganate)
//  D. MOLECULAR COMPOUND  :  two non-metals -> Greek prefixes (N2O4 dinitrogen
//        tetroxide), with the less electronegative element written first.
//  E. HYDRATES            :  CuSO4.5H2O -> copper(II) sulfate pentahydrate
//
//  Build :  g++ -std=c++17 -O2 -o nom inorganic_nomenclature.cpp
//  Run   :  ./nom                 (interactive; type a formula, "exit" to quit)
//           ./nom H2SO4           (one shot)
//           ./nom --test          (built-in self test)
// ============================================================================

#include <algorithm>
#include <cctype>
#include <cstring>
#include <initializer_list>
#include <iostream>
#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>

using namespace std;

// ===========================================================================
//  0.  small helpers
// ===========================================================================

static string toLower(string s) {
    for (char &c : s) c = (char)tolower((unsigned char)c);
    return s;
}

static string trim(const string &s) {
    size_t a = 0, b = s.size();
    while (a < b && isspace((unsigned char)s[a])) a++;
    while (b > a && isspace((unsigned char)s[b - 1])) b--;
    return s.substr(a, b - a);
}

static string cap(string s) {
    if (!s.empty()) s[0] = (char)toupper((unsigned char)s[0]);
    return s;
}

static string romanNum(int n) {
    static const char *t[] = {"0", "I", "II", "III", "IV", "V",
                              "VI", "VII", "VIII", "IX", "X", "XI", "XII"};
    if (n >= 0 && n <= 12) return t[n];
    return to_string(n);
}

static string greek(int n) {
    switch (n) {
        case 1: return "mono";
        case 2: return "di";
        case 3: return "tri";
        case 4: return "tetra";
        case 5: return "penta";
        case 6: return "hexa";
        case 7: return "hepta";
        case 8: return "octa";
        case 9: return "nona";
        case 10: return "deca";
        case 11: return "undeca";
        case 12: return "dodeca";
        default: return to_string(n);
    }
}

// Greek prefix glued to a base word, dropping the final vowel when the base
// starts with a vowel:  mono+oxide = monoxide, tetra+oxide = tetroxide.
static string greekOn(int n, const string &base) {
    string g = greek(n);
    if (!base.empty() && string("aeiou").find((char)tolower((unsigned char)base[0])) != string::npos &&
        (g[g.size() - 1] == 'a' || g[g.size() - 1] == 'o'))
        g.erase(g.size() - 1);
    return g + base;
}

// ===========================================================================
//  1.  element table
// ===========================================================================

struct Element {
    string sym;
    string name;      // "chlorine"
    string ideRoot;   // chloride
    string acidRoot;  // chloric
    string ateRoot;   // chlorate
    int cat;          // 0 metal, 1 non-metal, 2 metalloid, 3 noble gas
    double en;        // Pauling electronegativity
    vector<int> ox;   // common oxidation states
    int anionCharge;  // charge of the monatomic anion (negative) or 0
};

static map<string, Element> g_el;

static void addEl(const string &sym, const string &name, const string &ideRoot,
                  const string &acidRoot, const string &ateRoot, int cat,
                  double en, vector<int> ox, int anionCharge) {
    Element e;
    e.sym = sym;
    e.name = name;
    e.ideRoot = ideRoot;
    e.acidRoot = acidRoot;
    e.ateRoot = ateRoot;
    e.cat = cat;
    e.en = en;
    e.ox = ox;
    e.anionCharge = anionCharge;
    g_el[sym] = e;
}

static const Element *el(const string &s) {
    map<string, Element>::const_iterator it = g_el.find(s);
    return it == g_el.end() ? nullptr : &it->second;
}

static void initElements() {
    if (!g_el.empty()) return;

    addEl("H", "hydrogen", "hydr", "hydr", "hydr", 1, 2.20, {1, -1}, -1);
    addEl("He", "helium", "", "", "", 3, 0.0, {}, 0);
    addEl("Li", "lithium", "", "", "", 0, 0.98, {1}, 0);
    addEl("Be", "beryllium", "", "", "", 0, 1.57, {2}, 0);
    addEl("B", "boron", "bor", "bor", "bor", 2, 2.04, {3}, -3);
    addEl("C", "carbon", "carb", "carbon", "carbon", 1, 2.55, {4, 2, -4}, -4);
    addEl("N", "nitrogen", "nitr", "nitr", "nitr", 1, 3.04, {5, 3, 1, -3}, -3);
    addEl("O", "oxygen", "ox", "", "", 1, 3.44, {-2}, -2);
    addEl("F", "fluorine", "fluor", "fluor", "fluor", 1, 3.98, {-1}, -1);
    addEl("Ne", "neon", "", "", "", 3, 0.0, {}, 0);
    addEl("Na", "sodium", "", "", "", 0, 0.93, {1}, 0);
    addEl("Mg", "magnesium", "", "", "", 0, 1.31, {2}, 0);
    addEl("Al", "aluminium", "", "alumin", "alumin", 0, 1.61, {3}, 0);
    addEl("Si", "silicon", "silic", "silic", "silic", 2, 1.90, {4, -4}, -4);
    addEl("P", "phosphorus", "phosph", "phosphor", "phosph", 1, 2.19, {5, 3, 1, -3}, -3);
    addEl("S", "sulfur", "sulf", "sulfur", "sulf", 1, 2.58, {6, 4, 2, -2}, -2);
    addEl("Cl", "chlorine", "chlor", "chlor", "chlor", 1, 3.16, {7, 5, 3, 1, -1}, -1);
    addEl("Ar", "argon", "", "", "", 3, 0.0, {}, 0);
    addEl("K", "potassium", "", "", "", 0, 0.82, {1}, 0);
    addEl("Ca", "calcium", "", "", "", 0, 1.00, {2}, 0);
    addEl("Sc", "scandium", "", "", "", 0, 1.36, {3}, 0);
    addEl("Ti", "titanium", "", "titan", "titan", 0, 1.54, {4, 3, 2}, 0);
    addEl("V", "vanadium", "", "vanad", "vanad", 0, 1.63, {5, 4, 3, 2}, 0);
    addEl("Cr", "chromium", "", "chrom", "chrom", 0, 1.66, {3, 6, 2}, 0);
    addEl("Mn", "manganese", "", "mangan", "mangan", 0, 1.55, {2, 4, 6, 7, 3}, 0);
    addEl("Fe", "iron", "", "ferr", "ferr", 0, 1.83, {2, 3}, 0);
    addEl("Co", "cobalt", "", "cobalt", "cobalt", 0, 1.88, {2, 3}, 0);
    addEl("Ni", "nickel", "", "nickel", "nickel", 0, 1.91, {2, 3}, 0);
    addEl("Cu", "copper", "", "cupr", "cupr", 0, 1.90, {2, 1}, 0);
    addEl("Zn", "zinc", "", "", "", 0, 1.65, {2}, 0);
    addEl("Ga", "gallium", "", "", "", 0, 1.81, {3}, 0);
    addEl("Ge", "germanium", "", "german", "german", 2, 2.01, {4, 2}, 0);
    addEl("As", "arsenic", "arsen", "arsen", "arsen", 2, 2.18, {5, 3, -3}, -3);
    addEl("Se", "selenium", "selen", "selen", "selen", 1, 2.55, {6, 4, -2}, -2);
    addEl("Br", "bromine", "brom", "brom", "brom", 1, 2.96, {5, 3, 1, -1}, -1);
    addEl("Kr", "krypton", "", "", "", 3, 0.0, {}, 0);
    addEl("Rb", "rubidium", "", "", "", 0, 0.82, {1}, 0);
    addEl("Sr", "strontium", "", "", "", 0, 0.95, {2}, 0);
    addEl("Y", "yttrium", "", "", "", 0, 1.22, {3}, 0);
    addEl("Zr", "zirconium", "", "", "", 0, 1.33, {4}, 0);
    addEl("Nb", "niobium", "", "niob", "niob", 0, 1.60, {5, 3}, 0);
    addEl("Mo", "molybdenum", "", "molybd", "molybd", 0, 2.16, {6, 4}, 0);
    addEl("Tc", "technetium", "", "", "", 0, 1.90, {7}, 0);
    addEl("Ru", "ruthenium", "", "", "", 0, 2.20, {3, 4}, 0);
    addEl("Rh", "rhodium", "", "", "", 0, 2.28, {3}, 0);
    addEl("Pd", "palladium", "", "", "", 0, 2.20, {2, 4}, 0);
    addEl("Ag", "silver", "", "", "", 0, 1.93, {1}, 0);
    addEl("Cd", "cadmium", "", "", "", 0, 1.69, {2}, 0);
    addEl("In", "indium", "", "", "", 0, 1.78, {3}, 0);
    addEl("Sn", "tin", "", "stann", "stann", 0, 1.96, {4, 2}, 0);
    addEl("Sb", "antimony", "", "antimon", "antimon", 2, 2.05, {5, 3}, 0);
    addEl("Te", "tellurium", "tellur", "tellur", "tellur", 2, 2.10, {6, 4, -2}, -2);
    addEl("I", "iodine", "iod", "iod", "iod", 1, 2.66, {7, 5, 3, 1, -1}, -1);
    addEl("Xe", "xenon", "", "", "", 3, 0.0, {}, 0);
    addEl("Cs", "caesium", "", "", "", 0, 0.79, {1}, 0);
    addEl("Ba", "barium", "", "", "", 0, 0.89, {2}, 0);
    addEl("La", "lanthanum", "", "", "", 0, 1.10, {3}, 0);
    addEl("Ce", "cerium", "", "", "", 0, 1.12, {3, 4}, 0);
    addEl("Hf", "hafnium", "", "", "", 0, 1.30, {4}, 0);
    addEl("Ta", "tantalum", "", "tantal", "tantal", 0, 1.50, {5}, 0);
    addEl("W", "tungsten", "", "tungst", "tungst", 0, 2.36, {6, 4}, 0);
    addEl("Re", "rhenium", "", "", "", 0, 1.90, {7}, 0);
    addEl("Os", "osmium", "", "", "", 0, 2.20, {4, 8}, 0);
    addEl("Ir", "iridium", "", "", "", 0, 2.20, {3, 4}, 0);
    addEl("Pt", "platinum", "", "", "", 0, 2.28, {2, 4}, 0);
    addEl("Au", "gold", "", "aur", "aur", 0, 2.54, {3, 1}, 0);
    addEl("Hg", "mercury", "", "mercur", "mercur", 0, 2.00, {2, 1}, 0);
    addEl("Tl", "thallium", "", "", "", 0, 1.62, {1, 3}, 0);
    addEl("Pb", "lead", "", "plumb", "plumb", 0, 2.33, {2, 4}, 0);
    addEl("Bi", "bismuth", "", "bismuth", "bismuth", 0, 2.02, {3, 5}, 0);
    addEl("Po", "polonium", "", "", "", 2, 2.00, {4, 2}, 0);
    addEl("At", "astatine", "astat", "astat", "astat", 1, 2.20, {-1}, -1);
    addEl("Rn", "radon", "", "", "", 3, 0.0, {}, 0);
    addEl("Fr", "francium", "", "", "", 0, 0.70, {1}, 0);
    addEl("Ra", "radium", "", "", "", 0, 0.90, {2}, 0);
    addEl("Th", "thorium", "", "", "", 0, 1.30, {4}, 0);
    addEl("U", "uranium", "", "uran", "uran", 0, 1.38, {6, 4}, 0);
}

// ===========================================================================
//  2.  oxo-acid / oxo-anion dictionary      (element, oxidation state) -> names
// ===========================================================================

static map<pair<string, int>, pair<string, string> > g_oxo;  // -> (acid, anion)

static void putOxo(const string &sym, int ox, const string &acid, const string &anion) {
    g_oxo[make_pair(sym, ox)] = make_pair(acid, anion);
}

// oxidation state that corresponds to the "-ic" acid of each element
static map<string, int> g_icOx;

static void initOxo() {
    if (!g_oxo.empty()) return;

    // halogens
    for (int k = 0; k < 3; k++) {
        string sym = (k == 0 ? "Cl" : (k == 1 ? "Br" : "I"));
        string root = (k == 0 ? "chlor" : (k == 1 ? "brom" : "iod"));
        putOxo(sym, 1, "hypo" + root + "ous acid", "hypo" + root + "ite");
        putOxo(sym, 3, root + "ous acid", root + "ite");
        putOxo(sym, 5, root + "ic acid", root + "ate");
        putOxo(sym, 7, "per" + root + "ic acid", "per" + root + "ate");
    }
    // group 16
    putOxo("S", 2, "hyposulfurous acid", "hyposulfite");
    putOxo("S", 4, "sulfurous acid", "sulfite");
    putOxo("S", 6, "sulfuric acid", "sulfate");
    putOxo("Se", 4, "selenous acid", "selenite");
    putOxo("Se", 6, "selenic acid", "selenate");
    putOxo("Te", 4, "tellurous acid", "tellurite");
    putOxo("Te", 6, "telluric acid", "tellurate");
    // group 15
    putOxo("N", 1, "hyponitrous acid", "hyponitrite");
    putOxo("N", 3, "nitrous acid", "nitrite");
    putOxo("N", 5, "nitric acid", "nitrate");
    putOxo("P", 1, "hypophosphorous acid", "hypophosphite");
    putOxo("P", 3, "phosphorous acid", "phosphite");
    putOxo("P", 5, "phosphoric acid", "phosphate");
    putOxo("As", 3, "arsenous acid", "arsenite");
    putOxo("As", 5, "arsenic acid", "arsenate");
    putOxo("Sb", 3, "antimonous acid", "antimonite");
    putOxo("Sb", 5, "antimonic acid", "antimonate");
    putOxo("Bi", 5, "bismuthic acid", "bismuthate");
    // group 14 / 13
    putOxo("C", 4, "carbonic acid", "carbonate");
    putOxo("Si", 4, "silicic acid", "silicate");
    putOxo("Ge", 4, "germanic acid", "germanate");
    putOxo("Sn", 4, "stannic acid", "stannate");
    putOxo("Pb", 4, "plumbic acid", "plumbate");
    putOxo("B", 3, "boric acid", "borate");
    putOxo("Al", 3, "aluminic acid", "aluminate");
    // transition metals
    putOxo("Mn", 6, "manganic acid", "manganate");
    putOxo("Mn", 7, "permanganic acid", "permanganate");
    putOxo("Cr", 6, "chromic acid", "chromate");
    putOxo("Mo", 6, "molybdic acid", "molybdate");
    putOxo("W", 6, "tungstic acid", "tungstate");
    putOxo("V", 5, "vanadic acid", "vanadate");
    putOxo("Fe", 6, "ferric acid", "ferrate");
    putOxo("Ti", 4, "titanic acid", "titanate");
    putOxo("U", 6, "uranic acid", "uranate");
    putOxo("Nb", 5, "niobic acid", "niobate");
    putOxo("Ta", 5, "tantalic acid", "tantalate");

    g_icOx["Cl"] = 5; g_icOx["Br"] = 5; g_icOx["I"] = 5;
    g_icOx["S"] = 6;  g_icOx["Se"] = 6; g_icOx["Te"] = 6;
    g_icOx["N"] = 5;  g_icOx["P"] = 5;  g_icOx["As"] = 5;
    g_icOx["C"] = 4;  g_icOx["Si"] = 4; g_icOx["B"] = 3;
    g_icOx["Mn"] = 6; g_icOx["Cr"] = 6; g_icOx["Mo"] = 6;
    g_icOx["W"] = 6;  g_icOx["V"] = 5;  g_icOx["Sn"] = 4;
    g_icOx["Sb"] = 5; g_icOx["Bi"] = 5; g_icOx["Al"] = 3;
    g_icOx["Ti"] = 4; g_icOx["Ge"] = 4; g_icOx["Pb"] = 4;
    g_icOx["Fe"] = 6; g_icOx["U"] = 6;  g_icOx["Nb"] = 5;
    g_icOx["Ta"] = 5;
}

// Look up / build the acid and anion name for a central atom in a given
// oxidation state.  Falls back to the per-/hypo-/-ous/-ic pattern.
static bool lookupOxo(const string &sym, int ox, string &acid, string &anion,
                      string &how) {
    map<pair<string, int>, pair<string, string> >::const_iterator it =
        g_oxo.find(make_pair(sym, ox));
    if (it != g_oxo.end()) {
        acid = it->second.first;
        anion = it->second.second;
        how = "standard name from the oxo-acid table";
        return true;
    }
    map<string, int>::const_iterator ic = g_icOx.find(sym);
    if (ic == g_icOx.end()) return false;

    const Element *e = el(sym);
    string aroot = (e && !e->acidRoot.empty()) ? e->acidRoot : toLower(sym);
    string troot = (e && !e->ateRoot.empty()) ? e->ateRoot : aroot;
    int base = ic->second;
    int d = ox - base;

    if (d == 0) {
        acid = aroot + "ic acid";  anion = troot + "ate";
        how = "same oxygen count as the -ic acid -> -ic acid / -ate";
        return true;
    }
    if (d == -2) {
        acid = aroot + "ous acid"; anion = troot + "ite";
        how = "one oxygen less than the -ic acid -> -ous acid / -ite";
        return true;
    }
    if (d == 2) {
        acid = "per" + aroot + "ic acid"; anion = "per" + troot + "ate";
        how = "one oxygen more than the -ic acid -> per- -ic acid / per- -ate";
        return true;
    }
    if (d == -4) {
        acid = "hypo" + aroot + "ous acid"; anion = "hypo" + troot + "ite";
        how = "two oxygens less than the -ic acid -> hypo- -ous acid / hypo- -ite";
        return true;
    }
    return false;
}

// ===========================================================================
//  3.  polyatomic ions
// ===========================================================================

struct PolyIon {
    vector<pair<string, int> > atoms;
    int charge;
    string name;
    string alt;
};

static vector<PolyIon> g_poly;

static void addPoly(vector<pair<string, int> > atoms, int charge,
                    const string &name, const string &alt = "") {
    PolyIon p;
    p.atoms = atoms;
    p.charge = charge;
    p.name = name;
    p.alt = alt;
    g_poly.push_back(p);
}

static void initPoly() {
    if (!g_poly.empty()) return;

    addPoly({{"N", 1}, {"H", 4}}, 1, "ammonium");
    addPoly({{"H", 3}, {"O", 1}}, 1, "hydronium");
    addPoly({{"O", 1}, {"H", 1}}, -1, "hydroxide");
    addPoly({{"C", 1}, {"N", 1}}, -1, "cyanide");
    addPoly({{"S", 1}, {"C", 1}, {"N", 1}}, -1, "thiocyanate");
    addPoly({{"N", 3}}, -1, "azide");
    addPoly({{"N", 1}, {"O", 3}}, -1, "nitrate");
    addPoly({{"N", 1}, {"O", 2}}, -1, "nitrite");
    addPoly({{"S", 1}, {"O", 4}}, -2, "sulfate");
    addPoly({{"S", 1}, {"O", 3}}, -2, "sulfite");
    addPoly({{"S", 2}, {"O", 3}}, -2, "thiosulfate");
    addPoly({{"S", 2}, {"O", 5}}, -2, "disulfite", "metabisulfite");
    addPoly({{"S", 2}, {"O", 7}}, -2, "disulfate", "pyrosulfate");
    addPoly({{"S", 2}, {"O", 8}}, -2, "peroxodisulfate", "persulfate");
    addPoly({{"H", 1}, {"S", 1}, {"O", 4}}, -1, "hydrogen sulfate", "bisulfate");
    addPoly({{"H", 1}, {"S", 1}, {"O", 3}}, -1, "hydrogen sulfite", "bisulfite");
    addPoly({{"H", 1}, {"S", 1}}, -1, "hydrogen sulfide", "bisulfide");
    addPoly({{"C", 1}, {"O", 3}}, -2, "carbonate");
    addPoly({{"H", 1}, {"C", 1}, {"O", 3}}, -1, "hydrogen carbonate", "bicarbonate");
    addPoly({{"C", 2}, {"O", 4}}, -2, "oxalate");
    addPoly({{"C", 2}, {"H", 3}, {"O", 2}}, -1, "acetate", "ethanoate");
    addPoly({{"P", 1}, {"O", 4}}, -3, "phosphate");
    addPoly({{"H", 1}, {"P", 1}, {"O", 4}}, -2, "hydrogen phosphate");
    addPoly({{"H", 2}, {"P", 1}, {"O", 4}}, -1, "dihydrogen phosphate");
    addPoly({{"P", 2}, {"O", 7}}, -4, "diphosphate", "pyrophosphate");
    addPoly({{"Cr", 1}, {"O", 4}}, -2, "chromate");
    addPoly({{"Cr", 2}, {"O", 7}}, -2, "dichromate");
    addPoly({{"Mn", 1}, {"O", 4}}, -1, "permanganate");
    addPoly({{"Mn", 1}, {"O", 4}}, -2, "manganate");
    addPoly({{"Cl", 1}, {"O", 1}}, -1, "hypochlorite");
    addPoly({{"Cl", 1}, {"O", 2}}, -1, "chlorite");
    addPoly({{"Cl", 1}, {"O", 3}}, -1, "chlorate");
    addPoly({{"Cl", 1}, {"O", 4}}, -1, "perchlorate");
    addPoly({{"Br", 1}, {"O", 3}}, -1, "bromate");
    addPoly({{"I", 1}, {"O", 3}}, -1, "iodate");
    addPoly({{"I", 1}, {"O", 4}}, -1, "periodate");
    addPoly({{"O", 2}}, -2, "peroxide");
    addPoly({{"O", 2}}, -1, "superoxide");
    addPoly({{"B", 1}, {"O", 3}}, -3, "borate");
    addPoly({{"Si", 1}, {"O", 3}}, -2, "silicate");
    addPoly({{"Al", 1}, {"O", 2}}, -1, "aluminate");
    addPoly({{"S", 4}, {"O", 6}}, -2, "tetrathionate");
}

// ===========================================================================
//  4.  formula model + parser
// ===========================================================================

struct Unit {  // a composition: symbol -> atom count (per formula unit)
    map<string, int> atoms;
};

struct Term {  // one top-level chunk of a formula, e.g. Fe2 or (SO4)3
    Unit u;
    int mult;
};

struct Group {  // cation or anion part: per-unit composition + how many of them
    Unit unit;
    int mult;
};

static bool unitIs(const Unit &u, initializer_list<pair<const char *, int> > l) {
    if (u.atoms.size() != l.size()) return false;
    for (const pair<const char *, int> &p : l) {
        map<string, int>::const_iterator it = u.atoms.find(string(p.first));
        if (it == u.atoms.end() || it->second != p.second) return false;
    }
    return true;
}

static bool unitEquals(const Unit &a, const Unit &b) {
    if (a.atoms.size() != b.atoms.size()) return false;
    for (map<string, int>::const_iterator it = a.atoms.begin(); it != a.atoms.end(); ++it) {
        map<string, int>::const_iterator jt = b.atoms.find(it->first);
        if (jt == b.atoms.end() || jt->second != it->second) return false;
    }
    return true;
}

static int readNumber(const string &s, size_t &p) {
    int n = 0;
    bool any = false;
    while (p < s.size() && isdigit((unsigned char)s[p])) {
        any = true;
        n = n * 10 + (s[p] - '0');
        p++;
    }
    return any ? n : 1;
}

// normalise the raw input: unicode subscripts, hydrate dots, spaces
static string normalize(const string &in) {
    string s;
    for (size_t i = 0; i < in.size();) {
        unsigned char c = (unsigned char)in[i];
        // UTF-8 subscript digits  U+2080..U+2089  = E2 82 80..89
        if (c == 0xE2 && i + 2 < in.size() && (unsigned char)in[i + 1] == 0x82) {
            unsigned char t = (unsigned char)in[i + 2];
            if (t >= 0x80 && t <= 0x89) {
                s += (char)('0' + (t - 0x80));
                i += 3;
                continue;
            }
        }
        // U+00B7 middle dot  = C2 B7
        if (c == 0xC2 && i + 1 < in.size() && (unsigned char)in[i + 1] == 0xB7) {
            s += '.';
            i += 2;
            continue;
        }
        // U+22C5 dot operator = E2 8B 85
        if (c == 0xE2 && i + 2 < in.size() && (unsigned char)in[i + 1] == 0x8B &&
            (unsigned char)in[i + 2] == 0x85) {
            s += '.';
            i += 3;
            continue;
        }
        // U+2219 bullet operator = E2 88 99
        if (c == 0xE2 && i + 2 < in.size() && (unsigned char)in[i + 1] == 0x88 &&
            (unsigned char)in[i + 2] == 0x99) {
            s += '.';
            i += 3;
            continue;
        }
        if (c == '*' || c == '~') {
            s += '.';
            i++;
            continue;
        }
        if (isspace(c)) {
            i++;
            continue;
        }
        s += (char)c;
        i++;
    }
    return s;
}

static void stripState(string &s, bool &aq) {
    const char *marks[] = {"(aq)", "(s)", "(l)", "(g)"};
    string l = toLower(s);
    for (int m = 0; m < 4; m++) {
        size_t len = strlen(marks[m]);
        size_t p;
        while ((p = l.find(marks[m])) != string::npos) {
            if (m == 0) aq = true;
            s.erase(p, len);
            l.erase(p, len);
        }
    }
}

static bool extractCharge(string &s, int &charge) {
    charge = 0;
    size_t p = s.find('^');
    if (p == string::npos) return true;
    string tail = s.substr(p + 1);
    s = s.substr(0, p);
    int sign = 1;
    if (!tail.empty() && (tail[tail.size() - 1] == '+' || tail[tail.size() - 1] == '-')) {
        if (tail[tail.size() - 1] == '-') sign = -1;
        tail.erase(tail.size() - 1);
    }
    int mag = 1;
    bool any = false;
    for (size_t i = 0; i < tail.size(); i++) {
        if (!isdigit((unsigned char)tail[i])) return false;
        if (!any) { mag = 0; any = true; }
        mag = mag * 10 + (tail[i] - '0');
    }
    charge = sign * mag;
    return true;
}

static vector<string> splitTopLevel(const string &s, char sep) {
    vector<string> out;
    int depth = 0;
    string cur;
    for (size_t i = 0; i < s.size(); i++) {
        char c = s[i];
        if (c == '(' || c == '[') depth++;
        if (c == ')' || c == ']') depth--;
        if (c == sep && depth == 0) {
            out.push_back(cur);
            cur.clear();
        } else {
            cur += c;
        }
    }
    out.push_back(cur);
    return out;
}

// parse one bracket group or element
static bool parseOne(const string &s, size_t &p, Term &t, string &err) {
    t.mult = 1;
    if (p >= s.size()) { err = "empty formula"; return false; }

    if (s[p] == '(' || s[p] == '[') {
        char close = (s[p] == '(') ? ')' : ']';
        p++;
        int depth = 1;
        string inner;
        while (p < s.size() && depth > 0) {
            if (s[p] == '(' || s[p] == '[') depth++;
            if (s[p] == ')' || s[p] == ']') {
                depth--;
                if (depth == 0) { p++; break; }
            }
            inner += s[p];
            p++;
        }
        if (depth != 0) { err = "unbalanced brackets"; return false; }
        if (p >= s.size() || s[p] != close) { /* tolerated */ }
        vector<Term> sub;
        if (!inner.empty()) {
            // recursive parse of the inside
            size_t q = 0;
            while (q < inner.size()) {
                Term st;
                if (!parseOne(inner, q, st, err)) return false;
                sub.push_back(st);
            }
        }
        for (size_t i = 0; i < sub.size(); i++)
            for (map<string, int>::iterator it = sub[i].u.atoms.begin();
                 it != sub[i].u.atoms.end(); ++it)
                t.u.atoms[it->first] += it->second * sub[i].mult;
        t.mult = readNumber(s, p);
        return true;
    }

    if (isupper((unsigned char)s[p])) {
        string sym(1, s[p]);
        p++;
        if (p < s.size() && islower((unsigned char)s[p])) {
            sym += s[p];
            p++;
        }
        if (!el(sym)) { err = "unknown element symbol '" + sym + "'"; return false; }
        t.u.atoms[sym] += 1;
        t.mult = readNumber(s, p);
        return true;
    }

    err = string("unexpected character '") + s[p] + "'";
    return false;
}

static bool parseTerms(const string &s, vector<Term> &out, string &err) {
    size_t p = 0;
    while (p < s.size()) {
        Term t;
        if (!parseOne(s, p, t, err)) return false;
        out.push_back(t);
    }
    return !out.empty();
}

// "h2o" -> "H2O", "cuso4" -> "CuSO4"  (only used when the normal parse fails)
static string smartNormalize(const string &s) {
    string out;
    for (size_t i = 0; i < s.size();) {
        if (isalpha((unsigned char)s[i])) {
            string two;
            two += (char)toupper((unsigned char)s[i]);
            if (i + 1 < s.size() && isalpha((unsigned char)s[i + 1])) {
                two += (char)tolower((unsigned char)s[i + 1]);
            }
            if (two.size() == 2 && el(two)) {
                out += two;
                i += 2;
            } else {
                out += (char)toupper((unsigned char)s[i]);
                i += 1;
            }
        } else {
            out += s[i];
            i++;
        }
    }
    return out;
}

static Unit unitFromTerms(const vector<Term> &ts, size_t from, size_t to) {
    Unit u;
    for (size_t i = from; i < to; i++)
        for (map<string, int>::const_iterator it = ts[i].u.atoms.begin();
             it != ts[i].u.atoms.end(); ++it)
            u.atoms[it->first] += it->second * ts[i].mult;
    return u;
}

static Group groupFromTerms(const vector<Term> &ts, size_t from, size_t to) {
    Group g;
    if (to - from == 1) {
        g.unit = ts[from].u;
        g.mult = ts[from].mult;
    } else {
        g.unit = unitFromTerms(ts, from, to);
        g.mult = 1;
    }
    return g;
}

// ===========================================================================
//  5.  formula string for display  (SO4, HSO4, OH, Cr2O7 ...)
// ===========================================================================

static string unitFormula(const Unit &u) {
    string out;
    if (unitIs(u, {{"N", 1}, {"H", 4}})) return "NH4";
    if (unitIs(u, {{"H", 3}, {"O", 1}})) return "H3O";
    int nO = 0, nH = 0;
    map<string, int>::const_iterator itO = u.atoms.find("O");
    map<string, int>::const_iterator itH = u.atoms.find("H");
    if (itO != u.atoms.end()) nO = itO->second;
    if (itH != u.atoms.end()) nH = itH->second;

    if (nO > 0 && u.atoms.size() == 2 && nH > 0) {  // OH
        out = "O";
        if (nO > 1) out += to_string(nO);
        out += "H";
        if (nH > 1) out += to_string(nH);
        return out;
    }
    if (nO > 0 && nH > 0) {  // HSO4, HCO3, H2PO4
        out = "H";
        if (nH > 1) out += to_string(nH);
        for (map<string, int>::const_iterator it = u.atoms.begin(); it != u.atoms.end(); ++it) {
            if (it->first == "H" || it->first == "O") continue;
            out += it->first;
            if (it->second > 1) out += to_string(it->second);
        }
        out += "O";
        if (nO > 1) out += to_string(nO);
        return out;
    }
    // electronegativity ascending, ties by symbol
    vector<string> syms;
    for (map<string, int>::const_iterator it = u.atoms.begin(); it != u.atoms.end(); ++it)
        syms.push_back(it->first);
    sort(syms.begin(), syms.end(), [](const string &a, const string &b) {
        const Element *ea = el(a);
        const Element *eb = el(b);
        double xa = ea ? ea->en : 0.0;
        double xb = eb ? eb->en : 0.0;
        if (xa != xb) return xa < xb;
        return a < b;
    });
    for (size_t i = 0; i < syms.size(); i++) {
        out += syms[i];
        int n = u.atoms.at(syms[i]);
        if (n > 1) out += to_string(n);
    }
    return out;
}

static string chargeStr(int q) {
    int m = q < 0 ? -q : q;
    string s = to_string(m);
    s += (q < 0 ? "-" : "+");
    return s;
}

// ===========================================================================
//  6.  naming engine
// ===========================================================================

struct CationInfo {
    bool ok = false;
    string name;   // "iron"
    string alt;    // "ferric"
    string sym;
    int charge = 0;
    bool variable = false;
    bool poly = false;  // ammonium / hydronium
};

struct AnionInfo {
    bool ok = false;
    string name;     // "sulfate"
    string alt;
    int charge = 0;
    string central;
    int centralOx = 0;
    int centralCount = 0;
};

struct Result {
    bool ok = true;
    string err;
    string formula;
    string cls;
    string name;
    string alt;
    vector<string> detail;
    vector<string> steps;
    vector<string> notes;
};

static bool polyMatchExact(const Unit &u, int charge, PolyIon &out) {
    for (size_t i = 0; i < g_poly.size(); i++) {
        if (g_poly[i].charge != charge) continue;
        if (g_poly[i].atoms.size() != u.atoms.size()) continue;
        bool same = true;
        for (size_t j = 0; j < g_poly[i].atoms.size(); j++) {
            map<string, int>::const_iterator it = u.atoms.find(g_poly[i].atoms[j].first);
            if (it == u.atoms.end() || it->second != g_poly[i].atoms[j].second) {
                same = false;
                break;
            }
        }
        if (same) { out = g_poly[i]; return true; }
    }
    return false;
}

static bool polyMatchAny(const Unit &u) {
    for (size_t i = 0; i < g_poly.size(); i++) {
        if (g_poly[i].atoms.size() != u.atoms.size()) continue;
        bool same = true;
        for (size_t j = 0; j < g_poly[i].atoms.size(); j++) {
            map<string, int>::const_iterator it = u.atoms.find(g_poly[i].atoms[j].first);
            if (it == u.atoms.end() || it->second != g_poly[i].atoms[j].second) {
                same = false;
                break;
            }
        }
        if (same) return true;
    }
    return false;
}

// the single element of an oxo-anion (not O, not H); "" if none / ambiguous
static string centralOf(const Unit &u) {
    string c;
    for (map<string, int>::const_iterator it = u.atoms.begin(); it != u.atoms.end(); ++it) {
        if (it->first == "O" || it->first == "H") continue;
        if (!c.empty()) return "";  // more than one candidate
        c = it->first;
    }
    return c;
}

static bool resolveAnion(const Unit &u, int charge, AnionInfo &a) {
    a = AnionInfo();
    a.charge = charge;

    PolyIon p;
    if (polyMatchExact(u, charge, p)) {
        a.ok = true;
        a.name = p.name;
        a.alt = p.alt;
        return true;
    }

    if (u.atoms.size() == 1) {
        const string &sym = u.atoms.begin()->first;
        const Element *e = el(sym);
        if (!e || e->ideRoot.empty()) return false;
        a.ok = true;
        a.name = e->ideRoot + "ide";
        a.central = sym;
        a.centralCount = u.atoms.begin()->second;
        if (a.centralCount == 1) {
            a.centralOx = charge;
        } else {
            a.centralOx = charge / a.centralCount;
        }
        return true;
    }

    // generic oxo-anion
    string c = centralOf(u);
    if (c.empty()) return false;
    int nO = 0, nH = 0;
    if (u.atoms.count("O")) nO = u.atoms.at("O");
    if (u.atoms.count("H")) nH = u.atoms.at("H");
    int nC = u.atoms.at(c);
    int num = charge + 2 * nO - nH;
    if (num % nC != 0) return false;
    int ox = num / nC;
    string acid, an, how;
    if (!lookupOxo(c, ox, acid, an, how)) return false;
    if (nC > 1) an = "di" + an;
    a.ok = true;
    a.name = an;
    a.central = c;
    a.centralOx = ox;
    a.centralCount = nC;
    return true;
}

static int guessAnionCharge(const Unit &u) {
    if (u.atoms.size() == 1) {
        const Element *e = el(u.atoms.begin()->first);
        if (e && e->anionCharge != 0) return e->anionCharge;
        return -1;
    }
    // unique polyatomic match?
    int found = 0, ch = 0;
    for (size_t i = 0; i < g_poly.size(); i++) {
        if (g_poly[i].atoms.size() != u.atoms.size()) continue;
        bool same = true;
        for (size_t j = 0; j < g_poly[i].atoms.size(); j++) {
            map<string, int>::const_iterator it = u.atoms.find(g_poly[i].atoms[j].first);
            if (it == u.atoms.end() || it->second != g_poly[i].atoms[j].second) {
                same = false;
                break;
            }
        }
        if (same) { found++; ch = g_poly[i].charge; }
    }
    if (found >= 1) return ch;

    // oxo-anion: pick the charge that gives a sensible oxidation state
    string c = centralOf(u);
    if (!c.empty()) {
        int nO = u.atoms.count("O") ? u.atoms.at("O") : 0;
        int nH = u.atoms.count("H") ? u.atoms.at("H") : 0;
        int nC = u.atoms.at(c);
        const Element *e = el(c);
        for (int q = 1; q <= 4; q++) {
            int num = -q + 2 * nO - nH;
            if (num % nC != 0) continue;
            int ox = num / nC;
            if (ox <= 0) continue;
            bool known = false;
            if (e) for (size_t i = 0; i < e->ox.size(); i++) if (e->ox[i] == ox) known = true;
            if (known) return -q;
        }
    }
    return -1;
}

static bool resolveCation(const Unit &u, CationInfo &c) {
    c = CationInfo();
    if (u.atoms.size() == 1) {
        const string &sym = u.atoms.begin()->first;
        const Element *e = el(sym);
        if (!e) return false;
        if (sym == "H") {
            c.ok = true;
            c.name = "hydrogen";
            c.charge = 1;
            c.sym = "H";
            return true;
        }
        if (e->cat != 0) return false;  // non-metal cannot be a simple cation
        c.ok = true;
        c.sym = sym;
        c.name = e->name;
        c.variable = e->ox.size() > 1;
        c.charge = c.variable ? 0 : e->ox[0];
        return true;
    }
    if (unitIs(u, {{"N", 1}, {"H", 4}})) {
        c.ok = true;
        c.name = "ammonium";
        c.charge = 1;
        c.poly = true;
        return true;
    }
    if (unitIs(u, {{"H", 3}, {"O", 1}})) {
        c.ok = true;
        c.name = "hydronium";
        c.charge = 1;
        c.poly = true;
        return true;
    }
    return false;
}

// classical -ous / -ic names of metals
static map<pair<string, int>, string> g_classic;

static void initClassic() {
    if (!g_classic.empty()) return;
    g_classic[make_pair("Fe", 2)] = "ferrous";
    g_classic[make_pair("Fe", 3)] = "ferric";
    g_classic[make_pair("Cu", 1)] = "cuprous";
    g_classic[make_pair("Cu", 2)] = "cupric";
    g_classic[make_pair("Sn", 2)] = "stannous";
    g_classic[make_pair("Sn", 4)] = "stannic";
    g_classic[make_pair("Pb", 2)] = "plumbous";
    g_classic[make_pair("Pb", 4)] = "plumbic";
    g_classic[make_pair("Hg", 1)] = "mercurous";
    g_classic[make_pair("Hg", 2)] = "mercuric";
    g_classic[make_pair("Au", 1)] = "aurous";
    g_classic[make_pair("Au", 3)] = "auric";
    g_classic[make_pair("Co", 2)] = "cobaltous";
    g_classic[make_pair("Co", 3)] = "cobaltic";
    g_classic[make_pair("Ni", 2)] = "nickelous";
    g_classic[make_pair("Ni", 3)] = "nickelic";
    g_classic[make_pair("Cr", 2)] = "chromous";
    g_classic[make_pair("Cr", 3)] = "chromic";
    g_classic[make_pair("Mn", 2)] = "manganous";
    g_classic[make_pair("Mn", 3)] = "manganic";
    g_classic[make_pair("Sb", 3)] = "antimonous";
    g_classic[make_pair("Sb", 5)] = "antimonic";
    g_classic[make_pair("As", 3)] = "arsenous";
    g_classic[make_pair("As", 5)] = "arsenic";
}

// trivial names for common single-unit compounds
static map<string, pair<string, string> > g_trivial;

static string canonKey(const Unit &u) {
    string k;
    for (map<string, int>::const_iterator it = u.atoms.begin(); it != u.atoms.end(); ++it) {
        k += it->first;
        if (it->second > 1) k += to_string(it->second);
    }
    return k;
}

static void initTrivial() {
    if (!g_trivial.empty()) return;
    g_trivial["H2O"] = make_pair("water", "oxidane");
    g_trivial["H2O2"] = make_pair("hydrogen peroxide", "dioxidane");
    g_trivial["H3N"] = make_pair("ammonia", "azane");
    g_trivial["H2N2"] = make_pair("hydrazine", "diazane");
    g_trivial["H3P"] = make_pair("phosphine", "phosphane");
    g_trivial["H4Si"] = make_pair("silane", "");
    g_trivial["CH4"] = make_pair("methane", "");
    g_trivial["B2H6"] = make_pair("diborane", "");
    g_trivial["O3"] = make_pair("ozone", "trioxygen");
}

static bool isNonMetal(const string &sym) {
    const Element *e = el(sym);
    if (!e) return false;
    return e->cat == 1 || e->cat == 2 || e->cat == 3;
}

// ---------------------------------------------------------------------------
//  molecular naming (two non-metals) with Greek prefixes
// ---------------------------------------------------------------------------
static string molecularName(const Unit &u, Result &r) {
    vector<string> syms;
    for (map<string, int>::const_iterator it = u.atoms.begin(); it != u.atoms.end(); ++it)
        syms.push_back(it->first);
    sort(syms.begin(), syms.end(), [](const string &a, const string &b) {
        const Element *ea = el(a);
        const Element *eb = el(b);
        double xa = ea ? ea->en : 0.0;
        double xb = eb ? eb->en : 0.0;
        if (xa != xb) return xa < xb;
        return a < b;
    });
    if (syms.size() == 1) {
        const Element *e = el(syms[0]);
        int n = u.atoms.at(syms[0]);
        r.steps.push_back("Single element: " + e->name + " (" + greek(n) + "atomic form).");
        return e->name;
    }
    string out;
    for (size_t i = 0; i < syms.size(); i++) {
        const Element *e = el(syms[i]);
        int n = u.atoms.at(syms[i]);
        string base = (i == syms.size() - 1) ? (e->ideRoot + "ide") : e->name;
        if (i == 0 && n == 1) out += base;
        else out += greekOn(n, base);
        if (i + 1 < syms.size()) out += " ";
    }
    r.steps.push_back("Two non-metals -> molecular compound: Greek prefix for every count, "
                      "less electronegative element first, second element ends in -ide.");
    return out;
}

// ---------------------------------------------------------------------------
//  single formula unit: acid / molecular / element
// ---------------------------------------------------------------------------
static void nameSingleUnit(const Unit &u, Result &r, bool hFirst) {
    // a) one element only
    if (u.atoms.size() == 1) {
        const Element *e = el(u.atoms.begin()->first);
        r.cls = "Free element";
        r.name = e->name;
        int n = u.atoms.begin()->second;
        if (n > 1) r.alt = greek(n) + "atomic " + e->name;
        r.steps.push_back("A single element in its elemental form.");
        return;
    }

    int nH = u.atoms.count("H") ? u.atoms.at("H") : 0;
    int nO = u.atoms.count("O") ? u.atoms.at("O") : 0;
    string central = centralOf(u);

    // b) hydrogen + anion  -> acid
    if (hFirst && nH > 0 && (nO == 0 || !central.empty())) {
        const Element *ce = central.empty() ? nullptr : el(central);
        int nC = central.empty() ? 0 : u.atoms.at(central);

        if (nO == 0) {
            // ---- binary (hydra) acid -------------------------------------
            Unit anionU = u;
            anionU.atoms.erase("H");
            AnionInfo a;
            int need = -nH;
            if (!resolveAnion(anionU, need, a) && !resolveAnion(anionU, guessAnionCharge(anionU), a)) {
                r.ok = false;
                r.err = "cannot identify the anion of " + unitFormula(u);
                return;
            }
            string root;
            if (anionU.atoms.size() == 1 && ce && !ce->acidRoot.empty())
                root = ce->acidRoot;
            else {
                root = a.name;
                if (root.size() > 3 && root.substr(root.size() - 3) == "ide")
                    root = root.substr(0, root.size() - 3);
            }
            string acid = "hydro" + root + "ic acid";
            // a few irregular ones
            string key = canonKey(u);
            if (key == "CHN") acid = "hydrocyanic acid";
            if (key == "HN3") acid = "hydrazoic acid";
            if (key == "CHNS") acid = "thiocyanic acid";

            r.cls = "Binary (hydra) acid  -  hydrogen + non-metal, no oxygen";
            r.name = acid;
            r.alt = "hydrogen " + a.name + " (name of the pure compound / gas)";
            r.detail.push_back("Anion   : " + unitFormula(anionU) + "^" + chargeStr(need) +
                               " -> " + a.name);
            r.steps.push_back("Rule 1: H + non-metal and NO oxygen -> binary acid.");
            r.steps.push_back("Anion is " + a.name + ", so the root is '" + root + "'.");
            r.steps.push_back("Name = hydro + " + root + " + ic acid = " + acid + ".");
            r.notes.push_back("The name '" + acid + "' is used for the acid in water; "
                              "the pure gas is called hydrogen " + a.name + ".");
            return;
        }

        // ---- oxo-acid ----------------------------------------------------
        if (nC >= 1) {
            int num = 2 * nO - nH;  // charge of the acid is 0
            if (num % nC != 0) {
                r.ok = false;
                r.err = "cannot assign a whole-number oxidation state";
                return;
            }
            int ox = num / nC;
            string acid, an, how;
            bool found = lookupOxo(central, ox, acid, an, how);
            if (!found) {
                r.cls = "Oxo-acid";
                r.ok = false;
                r.err = "no standard acid name for " + central + " in oxidation state " +
                        chargeStr(ox);
                return;
            }
            if (nC > 1) {
                acid = "di" + acid;
                an = "di" + an;
            }

            r.cls = "Oxo-acid  -  hydrogen + oxygen + " +
                    string(ce && ce->cat == 0 ? "metal" : "non-metal") + " (" + central + ")";
            r.name = acid;
            r.detail.push_back("Central : " + central + " in oxidation state " + chargeStr(ox));
            Unit anionU = u;
            anionU.atoms["H"] -= nH;
            if (anionU.atoms["H"] <= 0) anionU.atoms.erase("H");
            r.detail.push_back("Anion   : " + unitFormula(anionU) + "^" + chargeStr(-nH) +
                               " -> " + an);
            r.steps.push_back("Oxidation state of " + central + " = (2 x " + to_string(nO) +
                              " (oxygen) - " + to_string(nH) + " (hydrogen)) / " +
                              to_string(nC) + " = " + chargeStr(ox) + ".");
            // the "one more / one less oxygen" reasoning, as in the textbook rule
            map<string, int>::const_iterator ic = g_icOx.find(central);
            if (ic != g_icOx.end() && nC == 1) {
                int base = ic->second;
                if ((base + nH) % 2 == 0) {
                    int oic = (base + nH) / 2;
                    string icAcid, icAn, icHow;
                if (lookupOxo(central, base, icAcid, icAn, icHow)) {
                        if (nO == oic + 1)
                            r.steps.push_back("This acid has one oxygen MORE than " + icAcid +
                                              " -> prefix 'per-'.");
                        else if (nO == oic)
                            r.steps.push_back("This acid has the same oxygen count as " +
                                              icAcid + " -> '-ic' acid.");
                        else if (nO == oic - 1)
                            r.steps.push_back("This acid has one oxygen LESS than " + icAcid +
                                              " -> '-ous' acid.");
                        else if (nO == oic - 2)
                            r.steps.push_back("This acid has two oxygens less than " + icAcid +
                                              " -> prefix 'hypo-' + '-ous'.");
                    }
                }
            }
            r.steps.push_back(how + " -> " + acid + ".");
            return;
        }
    }

    // c) trivial names
    map<string, pair<string, string> >::const_iterator tr = g_trivial.find(canonKey(u));
    if (tr != g_trivial.end()) {
        r.cls = "Common compound";
        r.name = tr->second.first;
        r.alt = tr->second.second;
        r.steps.push_back("Recognised as a common compound with a retained trivial name.");
        return;
    }

    // d) molecular
    bool allNonMetal = true;
    for (map<string, int>::const_iterator it = u.atoms.begin(); it != u.atoms.end(); ++it)
        if (!isNonMetal(it->first)) allNonMetal = false;

    if (allNonMetal) {
        r.cls = "Molecular (covalent) compound of non-metals";
        r.name = molecularName(u, r);
        return;
    }

    r.ok = false;
    r.err = "could not classify this formula";
}

// ---------------------------------------------------------------------------
//  ionic compound
// ---------------------------------------------------------------------------
static bool nameIonic(const vector<Term> &terms, Result &r) {
    int best = -1, bestScore = 0;
    for (size_t i = 1; i < terms.size(); i++) {
        Group cg = groupFromTerms(terms, 0, i);
        Group ag = groupFromTerms(terms, i, terms.size());
        CationInfo ci;
        if (!resolveCation(cg.unit, ci)) continue;
        int score = 10;
        if (ag.unit.atoms.size() == 1) score += 6;
        else if (polyMatchAny(ag.unit)) score += 8;
        else score += 4;
        if (i == 1 && cg.unit.atoms.size() == 1) score += 5;
        if (score > bestScore) { bestScore = score; best = (int)i; }
    }
    if (best < 0) return false;

    Group cg = groupFromTerms(terms, 0, (size_t)best);
    Group ag = groupFromTerms(terms, (size_t)best, terms.size());

    CationInfo ci;
    resolveCation(cg.unit, ci);

    int anionCharge = 0;
    bool guessed = false;

    // Na2O2 / KO2 style: the anion is a polyatomic ion (O2^2-, O2^-), not
    // several separate monatomic anions.
    if (!ci.variable && ci.charge != 0 && ag.mult > 1) {
        int total = ci.charge * cg.mult;
        Unit ex;
        for (map<string, int>::const_iterator it = ag.unit.atoms.begin();
             it != ag.unit.atoms.end(); ++it)
            ex.atoms[it->first] = it->second * ag.mult;
        PolyIon pp;
        if (polyMatchExact(ex, -total, pp)) {
            ag.unit = ex;
            ag.mult = 1;
        }
    }

    if (!ci.variable && ci.charge != 0) {
        int total = ci.charge * cg.mult;
        if (ag.mult > 0 && total % ag.mult == 0) {
            anionCharge = -total / ag.mult;
        } else {
            anionCharge = guessAnionCharge(ag.unit);
            guessed = true;
        }
    } else {
        anionCharge = guessAnionCharge(ag.unit);
        guessed = true;
    }

    AnionInfo a;
    if (!resolveAnion(ag.unit, anionCharge, a)) {
        // try other charges around the guess
        bool got = false;
        for (int q = 1; q <= 4 && !got; q++) {
            if (resolveAnion(ag.unit, -q, a)) got = true;
        }
        if (!got) return false;
        anionCharge = a.charge;
        guessed = true;
    }

    int totalNeg = anionCharge * ag.mult;  // negative
    int cationCharge = 0;
    bool mixedValence = false;
    if (!ci.variable && ci.charge != 0) {
        cationCharge = ci.charge;
    } else {
        if (cg.mult == 0 || (-totalNeg) % cg.mult != 0) mixedValence = true;
        else cationCharge = (-totalNeg) / cg.mult;
        ci.charge = cationCharge;
    }

    if (mixedValence) {
        // e.g. Fe3O4, Pb3O4 : no single oxidation state fits
        Unit whole = unitFromTerms(terms, 0, terms.size());
        r.cls = "Mixed-valence ionic compound";
        size_t mark = r.steps.size();
        r.name = molecularName(whole, r);
        r.steps.resize(mark);  // drop the "two non-metals" wording, it is ionic
        r.steps.push_back("No single oxidation state balances the charges, so the name is "
                          "built from element prefixes.");
        r.steps.push_back("Charge balance does not give a whole-number oxidation state for " +
                          ci.name + ", so the compound contains the metal in more than one "
                          "oxidation state.");
        r.steps.push_back("IUPAC writes such a formula with element prefixes: " + r.name + ".");
        r.notes.push_back("A Stock name with two roman numerals (e.g. iron(II,III) oxide) is "
                          "also acceptable.");
        return true;
    }

    // ---- build the names ----
    string cationName = ci.name;
    string cationAlt;
    if (!ci.poly) {
        bool needStock = ci.variable || (el(ci.sym) && el(ci.sym)->ox.size() > 1);
        if (needStock) cationName += "(" + romanNum(cationCharge) + ")";
        map<pair<string, int>, string>::const_iterator cl =
            g_classic.find(make_pair(ci.sym, cationCharge));
        if (cl != g_classic.end()) cationAlt = cl->second;
    }

    r.cls = "Ionic compound  -  cation + anion";
    r.name = cationName + " " + a.name;
    if (!cationAlt.empty()) {
        r.alt = cationAlt + " " + a.name;
        if (!a.alt.empty()) r.alt += " (" + a.alt + ")";
    } else if (!a.alt.empty()) {
        r.alt = cationName + " " + a.alt;
    }

    string catFormula = unitFormula(cg.unit);
    string anFormula = unitFormula(ag.unit);
    r.detail.push_back("Cation  : " + catFormula + "^" + chargeStr(cationCharge) + " -> " +
                       cationName + (cationAlt.empty() ? "" : "   [" + cationAlt + "]") +
                       (cg.mult > 1 ? "  x" + to_string(cg.mult) : ""));
    r.detail.push_back("Anion   : " + anFormula + "^" + chargeStr(anionCharge) + " -> " +
                       a.name + (a.alt.empty() ? "" : "   [" + a.alt + "]") +
                       (ag.mult > 1 ? "  x" + to_string(ag.mult) : ""));

    // ---- working ----
    r.steps.push_back("Formula splits into cation " + catFormula + (cg.mult > 1 ? " x" + to_string(cg.mult) : "") +
                      " and anion " + anFormula + (ag.mult > 1 ? " x" + to_string(ag.mult) : "") + ".");
    if (!a.central.empty()) {
        r.steps.push_back("Charge balance: " + to_string(cg.mult) + " x (" + chargeStr(cationCharge) +
                          ") + " + to_string(ag.mult) + " x (" + chargeStr(anionCharge) + ") = 0.");
        if (a.centralCount == 1 && ag.unit.atoms.size() > 1)
            r.steps.push_back("Oxidation state of " + a.central + " in " + anFormula + " = " +
                              chargeStr(a.centralOx) + ".");
    }
    if (ci.variable) {
        r.steps.push_back(ci.name + " has more than one common oxidation state, so Stock "
                          "notation (roman numeral in brackets) is used: " +
                          cationName + ".");
        if (!cationAlt.empty())
            r.steps.push_back("Old system name: " + cationAlt + " " + a.name + ".");
    }
    if (guessed)
        r.notes.push_back("The anion charge was deduced from the formula; "
                          "check it against the compound you meant.");
    r.notes.push_back("Ionic names take no Greek prefixes; the formula itself shows the ratio.");
    return true;
}

// ---------------------------------------------------------------------------
//  main entry
// ---------------------------------------------------------------------------
static Result analyze(const string &raw) {
    Result r;
    r.formula = trim(raw);

    bool aq = false;
    string s = normalize(r.formula);
    stripState(s, aq);

    int charge = 0;
    if (!extractCharge(s, charge)) {
        r.ok = false;
        r.err = "bad charge notation (use e.g. SO4^2-)";
        return r;
    }
    if (s.empty()) {
        r.ok = false;
        r.err = "empty formula";
        return r;
    }

    vector<string> parts = splitTopLevel(s, '.');
    string main = parts[0];

    vector<Term> terms;
    string err;
    if (!parseTerms(main, terms, err)) {
        // second chance: fix lower-case input like "h2so4"
        string fixed = smartNormalize(main);
        terms.clear();
        if (!parseTerms(fixed, terms, err)) {
            r.ok = false;
            r.err = err;
            return r;
        }
    }

    // hydrates
    string hydrateName;
    for (size_t i = 1; i < parts.size(); i++) {
        string p = parts[i];
        if (p.empty()) continue;
        size_t q = 0;
        int coef = 1;
        if (isdigit((unsigned char)p[q])) coef = readNumber(p, q);
        vector<Term> ht;
        string e2;
        if (!parseTerms(p.substr(q), ht, e2)) {
            r.ok = false;
            r.err = "cannot parse the hydrate part '" + p + "'";
            return r;
        }
        Unit hu = unitFromTerms(ht, 0, ht.size());
        string word = (unitIs(hu, {{"H", 2}, {"O", 1}})) ? "hydrate" : ("adduct of " + unitFormula(hu));
        if (!hydrateName.empty()) hydrateName += " ";
        hydrateName += greek(coef) + word;
    }

    // a formula given with an explicit charge is a single ion
    if (charge != 0 && hydrateName.empty()) {
        Unit u = unitFromTerms(terms, 0, terms.size());
        if (charge > 0) {
            CationInfo ci;
            if (resolveCation(u, ci)) {
                string nm = ci.name;
                if (!ci.poly && ci.sym != "H" &&
                    (ci.variable || (el(ci.sym) && el(ci.sym)->ox.size() > 1)))
                    nm += "(" + romanNum(charge) + ")";
                r.cls = "Ion  -  cation";
                r.name = nm;
                r.detail.push_back("Charge  : " + chargeStr(charge));
                r.steps.push_back("The formula carries a " + chargeStr(charge) +
                                  " charge, so it is a cation.");
                return r;
            }
        } else {
            AnionInfo a;
            if (resolveAnion(u, charge, a)) {
                r.cls = "Ion  -  anion";
                r.name = a.name;
                r.detail.push_back("Charge  : " + chargeStr(charge));
                if (!a.central.empty() && a.centralCount == 1)
                    r.detail.push_back("Oxidation state of " + a.central + " = " +
                                       chargeStr(a.centralOx));
                r.steps.push_back("The formula carries a " + chargeStr(charge) +
                                  " charge, so it is an anion.");
                return r;
            }
        }
    }

    bool hFirst = (terms[0].u.atoms.size() == 1 && terms[0].u.atoms.count("H") > 0);

    if (terms.size() == 1 || hFirst) {
        Unit u = unitFromTerms(terms, 0, terms.size());
        nameSingleUnit(u, r, hFirst);
    } else {
        if (!nameIonic(terms, r)) {
            Unit u = unitFromTerms(terms, 0, terms.size());
            nameSingleUnit(u, r, false);
        }
    }

    if (r.ok && !hydrateName.empty()) {
        r.name += " " + hydrateName;
        if (!r.alt.empty()) r.alt += " " + hydrateName;
        r.cls += "  (hydrate)";
        r.steps.push_back("Water of crystallisation -> " + hydrateName + ".");
    }
    if (r.ok && aq && r.cls.find("Binary") != string::npos) {
        r.notes.push_back("(aq) marked: the acid name is the correct one for a solution.");
    }
    return r;
}

// ===========================================================================
//  7.  output
// ===========================================================================

static void printResult(const Result &r) {
    cout << "\n";
    cout << "Formula : " << r.formula << "\n";
    if (!r.ok) {
        cout << "Sorry   : " << r.err << "\n";
        return;
    }
    cout << "Class   : " << r.cls << "\n";
    for (size_t i = 0; i < r.detail.size(); i++) cout << r.detail[i] << "\n";
    cout << "NAME    : " << r.name << "\n";
    if (!r.alt.empty()) cout << "Also    : " << r.alt << "\n";
    if (!r.steps.empty()) {
        cout << "Working :\n";
        for (size_t i = 0; i < r.steps.size(); i++)
            cout << "  " << (i + 1) << ") " << r.steps[i] << "\n";
    }
    for (size_t i = 0; i < r.notes.size(); i++) cout << "Note    : " << r.notes[i] << "\n";
}

static void printBanner() {
    cout << "================================================================\n";
    cout << "  Inorganic nomenclature engine   (v1.0)\n";
    cout << "  Type a formula and press Enter.  'help' for examples,\n";
    cout << "  'exit' to quit.  Subscripts may be written plain (H2SO4)\n";
    cout << "  or as unicode (H" << "\u2082" << "SO" << "\u2084" << ").\n";
    cout << "================================================================\n";
}

static void printHelp() {
    cout << "\nExamples you can try:\n"
            "  HCl            H2SO4          HNO3          H3PO4\n"
            "  HClO           HClO2          HClO3         HClO4\n"
            "  H2S            HCN            H2CO3         H2Cr2O7\n"
            "  NaCl           CaCl2          FeCl3         FeCl2\n"
            "  CuSO4          Al2(SO4)3      KMnO4         K2Cr2O7\n"
            "  NaOH           Ca(OH)2        NH4NO3        (NH4)2SO4\n"
            "  NaHCO3         Na2S2O3        Ca(ClO)2      Pb(NO3)2\n"
            "  CO2            N2O4           P4O10         SF6\n"
            "  CuSO4.5H2O     SO4^2-         NH4^+\n\n";
}

// ===========================================================================
//  8.  self test
// ===========================================================================

static int runTests() {
    struct Case { const char *f; const char *want; };
    vector<Case> cases = {
        // binary acids
        {"HCl", "hydrochloric acid"},
        {"H2S", "hydrosulfuric acid"},
        {"HF", "hydrofluoric acid"},
        {"HBr", "hydrobromic acid"},
        {"HI", "hydroiodic acid"},
        {"HCN", "hydrocyanic acid"},
        // oxo-acids : -ic / -ous
        {"H2SO4", "sulfuric acid"},
        {"H2SO3", "sulfurous acid"},
        {"HNO3", "nitric acid"},
        {"HNO2", "nitrous acid"},
        {"H3PO4", "phosphoric acid"},
        {"H3PO3", "phosphorous acid"},
        {"H2CO3", "carbonic acid"},
        {"H2SiO3", "silicic acid"},
        {"H3BO3", "boric acid"},
        // oxo-acids : per- / hypo-
        {"HClO4", "perchloric acid"},
        {"HClO3", "chloric acid"},
        {"HClO2", "chlorous acid"},
        {"HClO", "hypochlorous acid"},
        {"HBrO3", "bromic acid"},
        {"HIO4", "periodic acid"},
        // metal oxo-acids
        {"HMnO4", "permanganic acid"},
        {"H2MnO4", "manganic acid"},
        {"H2CrO4", "chromic acid"},
        {"H2Cr2O7", "dichromic acid"},
        {"H2S2O7", "disulfuric acid"},
        // special
        {"H2O", "water"},
        {"H2O2", "hydrogen peroxide"},
        {"NH3", "ammonia"},
        {"O2", "oxygen"},
        // ionic, fixed valence
        {"NaCl", "sodium chloride"},
        {"CaCl2", "calcium chloride"},
        {"MgO", "magnesium oxide"},
        {"Al2O3", "aluminium oxide"},
        {"Al2(SO4)3", "aluminium sulfate"},
        {"ZnS", "zinc sulfide"},
        {"AgNO3", "silver nitrate"},
        {"BaSO4", "barium sulfate"},
        {"Na2CO3", "sodium carbonate"},
        {"KNO3", "potassium nitrate"},
        {"KF", "potassium fluoride"},
        {"Li2O", "lithium oxide"},
        {"Na2S", "sodium sulfide"},
        {"Ca3N2", "calcium nitride"},
        {"Na2O2", "sodium peroxide"},
        {"CaCO3", "calcium carbonate"},
        {"NaOH", "sodium hydroxide"},
        {"Ca(OH)2", "calcium hydroxide"},
        {"NaHCO3", "sodium hydrogen carbonate"},
        {"NaClO", "sodium hypochlorite"},
        {"KClO3", "potassium chlorate"},
        {"Ca(ClO)2", "calcium hypochlorite"},
        {"KMnO4", "potassium permanganate"},
        {"K2MnO4", "potassium manganate"},
        {"K2Cr2O7", "potassium dichromate"},
        {"Na2S2O3", "sodium thiosulfate"},
        {"Na2C2O4", "sodium oxalate"},
        {"NH4Cl", "ammonium chloride"},
        {"NH4NO3", "ammonium nitrate"},
        {"(NH4)2SO4", "ammonium sulfate"},
        // ionic, variable valence -> Stock notation
        {"FeCl3", "iron(III) chloride"},
        {"FeCl2", "iron(II) chloride"},
        {"Fe2O3", "iron(III) oxide"},
        {"CuSO4", "copper(II) sulfate"},
        {"CuCl", "copper(I) chloride"},
        {"SnCl4", "tin(IV) chloride"},
        {"MnO2", "manganese(IV) oxide"},
        {"CrCl3", "chromium(III) chloride"},
        {"Pb(NO3)2", "lead(II) nitrate"},
        // molecular
        {"CO2", "carbon dioxide"},
        {"CO", "carbon monoxide"},
        {"N2O4", "dinitrogen tetroxide"},
        {"N2O", "dinitrogen monoxide"},
        {"NO", "nitrogen monoxide"},
        {"NO2", "nitrogen dioxide"},
        {"SO2", "sulfur dioxide"},
        {"SO3", "sulfur trioxide"},
        {"SF6", "sulfur hexafluoride"},
        {"PCl5", "phosphorus pentachloride"},
        {"P4O10", "tetraphosphorus decoxide"},
        {"SiO2", "silicon dioxide"},
        // hydrates / ions / case handling
        {"CuSO4.5H2O", "copper(II) sulfate pentahydrate"},
        {"h2so4", "sulfuric acid"},
        {"H\u2082O", "water"},
        {"SO4^2-", "sulfate"},
        {"NH4^+", "ammonium"},
        {"HCl(aq)", "hydrochloric acid"},
        {"H2SeO4", "selenic acid"},
        {"H4P2O7", "diphosphoric acid"},
        {"NaHSO4", "sodium hydrogen sulfate"},
        {"CaHPO4", "calcium hydrogen phosphate"},
        {"NH4OH", "ammonium hydroxide"},
        {"Zn(NO3)2", "zinc nitrate"},
        {"Fe3O4", "triiron tetroxide"},
        {"XeF4", "xenon tetrafluoride"},
        {"CaH2", "calcium hydride"},
        {"BaO2", "barium peroxide"},
        {"Cu2O", "copper(I) oxide"},
        {"Hg2Cl2", "mercury(I) chloride"},
        {"PbO2", "lead(IV) oxide"},
        {"K2S2O8", "potassium peroxodisulfate"},
        {"NaAlO2", "sodium aluminate"},
        {"Al(OH)3", "aluminium hydroxide"},
        {"Fe(OH)3", "iron(III) hydroxide"},
    };

    int pass = 0, fail = 0;
    for (size_t i = 0; i < cases.size(); i++) {
        Result r = analyze(cases[i].f);
        string got = r.ok ? r.name : ("ERROR: " + r.err);
        if (got == cases[i].want) {
            pass++;
        } else {
            fail++;
            cout << "FAIL  " << cases[i].f << "\n      expected: " << cases[i].want
                 << "\n      got     : " << got << "\n";
        }
    }
    cout << "\n--------------------------------------------------\n";
    cout << "Self test: " << pass << " passed, " << fail << " failed, "
         << cases.size() << " total\n";
    cout << "--------------------------------------------------\n";
    return fail == 0 ? 0 : 1;
}

// ===========================================================================
//  9.  main
// ===========================================================================

int main(int argc, char **argv) {
    initElements();
    initOxo();
    initPoly();
    initClassic();
    initTrivial();

    if (argc > 1 && string(argv[1]) == "--test") return runTests();
    if (argc > 1 && string(argv[1]) == "--version") {
        cout << "inorganic_nomenclature 1.0\n";
        return 0;
    }
    if (argc > 1) {
        string in;
        for (int i = 1; i < argc; i++) {
            if (i > 1) in += " ";
            in += argv[i];
        }
        printResult(analyze(in));
        return 0;
    }

    printBanner();
    string line;
    while (true) {
        cout << "\nformula> " << flush;
        if (!getline(cin, line)) break;
        line = trim(line);
        if (line.empty()) continue;
        string l = toLower(line);
        if (l == "exit" || l == "quit" || l == "q") break;
        if (l == "help" || l == "?") { printHelp(); continue; }
        printResult(analyze(line));
    }
    cout << "\nbye\n";
    return 0;
}
