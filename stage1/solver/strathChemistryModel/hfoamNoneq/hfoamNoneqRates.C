#include "noneq_rates.hpp"
#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <string>

namespace hfoam_noneq {
namespace {
const long double R_J = 8.31446261815324L;
const long double R_CAL = R_J / 4.184L;
const long double HC_OVER_K = 1.438776877L;
const long double alpha_cvcv = 0.8L;
const long double neg_inf = -std::numeric_limits<long double>::infinity();
const char* const names[] = {"H2", "H", "O2", "O", "OH", "H2O", "HO2", "H2O2", "N2"};
const int elements[species_count][3] = {{2,0,0},{1,0,0},{0,2,0},{0,1,0},{1,1,0},{2,1,0},{1,2,0},{2,2,0},{0,0,2}};
const long double wavenumbers[] = {4401,0,1580,0,3738,1649,1098,371,2359};
const long double dissociation[] = {435779.9L,0,498360.L,0,429730.L,497321.L,205732.L,210450.L,944840.L};
const Reaction reactions[] = {
    {1, {{1, 0, 1, 0, 0, 0, 0, 0, 0}}, {{0, 1, 0, 0, 0, 0, 1, 0, 0}}, 100000000000000L, 0L, 56000L, false, Model::T, Model::CVCV, -1, 6, -1625.0L},
    {2, {{0, 1, 1, 0, 0, 0, 0, 0, 0}}, {{0, 0, 0, 1, 1, 0, 0, 0, 0}}, 260000000000000L, 0L, 16800L, false, Model::QCT, Model::T, -1, -1, 0L},
    {3, {{1, 0, 0, 1, 0, 0, 0, 0, 0}}, {{0, 1, 0, 0, 1, 0, 0, 0, 0}}, 18000000000L, 1L, 8900L, false, Model::QCT, Model::T, -1, -1, 0L},
    {4, {{1, 0, 0, 0, 1, 0, 0, 0, 0}}, {{0, 1, 0, 0, 0, 1, 0, 0, 0}}, 22000000000000L, 0L, 5150L, false, Model::QCT, Model::T, -1, -1, 0L},
    {5, {{0, 0, 0, 0, 2, 0, 0, 0, 0}}, {{0, 0, 0, 1, 0, 1, 0, 0, 0}}, 6300000000000L, 0L, 1090L, false, Model::CVCV, Model::CVCV, 4, 5, 17000.0L},
    {6, {{0, 1, 0, 0, 1, 0, 0, 0, 0}}, {{0, 0, 0, 0, 0, 1, 0, 0, 0}}, 2.2e+22L, -2L, 0L, true, Model::CVCV, Model::CVCV, 4, 5, 105000.0L},
    {7, {{0, 2, 0, 0, 0, 0, 0, 0, 0}}, {{1, 0, 0, 0, 0, 0, 0, 0, 0}}, 6.4e+17L, -1L, 0L, true, Model::T, Model::CVCV, -1, 0, 104000.0L},
    {8, {{0, 1, 0, 1, 0, 0, 0, 0, 0}}, {{0, 0, 0, 0, 1, 0, 0, 0, 0}}, 60000000000000000L, -0.59999999999999998L, 0L, true, Model::T, Model::CVCV, -1, 4, 99400.0L},
    {9, {{0, 1, 1, 0, 0, 0, 0, 0, 0}}, {{0, 0, 0, 0, 0, 0, 1, 0, 0}}, 2100000000000000L, 0L, -1000L, true, Model::CVCV, Model::CVCV, 2, 6, 48500.0L},
    {10, {{0, 1, 0, 0, 0, 0, 1, 0, 0}}, {{0, 0, 0, 0, 2, 0, 0, 0, 0}}, 140000000000000L, 0L, 1080L, false, Model::CVCV, Model::CVCV, 6, 4, 50500.0L},
    {11, {{0, 1, 0, 0, 0, 0, 1, 0, 0}}, {{0, 0, 0, 1, 0, 1, 0, 0, 0}}, 10000000000000L, 0L, 1080L, false, Model::CVCV, Model::T, 6, -1, 0L},
    {12, {{0, 0, 0, 1, 0, 0, 1, 0, 0}}, {{0, 0, 1, 0, 1, 0, 0, 0, 0}}, 15000000000000L, 0L, 950L, false, Model::CVCV, Model::T, 6, -1, 0L},
    {13, {{0, 0, 0, 0, 1, 0, 1, 0, 0}}, {{0, 0, 1, 0, 0, 1, 0, 0, 0}}, 8000000000000L, 0L, 0L, false, Model::T, Model::T, -1, -1, 0L},
    {14, {{0, 0, 0, 0, 0, 0, 2, 0, 0}}, {{0, 0, 1, 0, 0, 0, 0, 1, 0}}, 2000000000000L, 0L, 0L, false, Model::CVCV, Model::T, 6, -1, 0L},
    {15, {{0, 1, 0, 0, 0, 0, 0, 1, 0}}, {{1, 0, 0, 0, 0, 0, 1, 0, 0}}, 1400000000000L, 0L, 3600L, false, Model::CVCV, Model::T, 7, -1, 0L},
    {16, {{0, 0, 0, 1, 0, 0, 0, 1, 0}}, {{0, 0, 0, 0, 1, 0, 1, 0, 0}}, 14000000000000L, 0L, 6400L, false, Model::CVCV, Model::T, 7, -1, 0L},
    {17, {{0, 0, 0, 0, 1, 0, 0, 1, 0}}, {{0, 0, 0, 0, 0, 1, 1, 0, 0}}, 6100000000000L, 0L, 1430L, false, Model::T, Model::T, -1, -1, 0L},
    {18, {{0, 0, 0, 0, 0, 0, 0, 1, 0}}, {{0, 0, 0, 0, 2, 0, 0, 0, 0}}, 1.2e+17L, 0L, 45500L, true, Model::CVCV, Model::CVCV, 7, 4, 0L},
    {19, {{0, 0, 0, 2, 0, 0, 0, 0, 0}}, {{0, 0, 1, 0, 0, 0, 0, 0, 0}}, 60000000000000L, 0L, -1800L, true, Model::T, Model::CVCV, -1, 2, 118000.0L}
};
const long double efficiencies[][species_count] = {
    {1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L},
    {1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L},
    {1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L},
    {1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L},
    {1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L},
    {1L, 1L, 1L, 1L, 1L, 6L, 1L, 1L, 1L},
    {2L, 1L, 1L, 1L, 1L, 6L, 1L, 1L, 1L},
    {1L, 1L, 1L, 1L, 1L, 5L, 1L, 1L, 1L},
    {2L, 1L, 1L, 1L, 1L, 16L, 1L, 1L, 1L},
    {1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L},
    {1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L},
    {1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L},
    {1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L},
    {1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L},
    {1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L},
    {1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L},
    {1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L},
    {1L, 1L, 1L, 1L, 1L, 15L, 1L, 1L, 1L},
    {1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L}
};

static_assert
(
    sizeof(reactions)/sizeof(reactions[0]) == reaction_count,
    "Reaction table size differs from reaction_count"
);
static_assert
(
    sizeof(efficiencies)/sizeof(efficiencies[0]) == reaction_count,
    "Third-body table size differs from reaction_count"
);

void require_temperature(double T)
{
    if (!(T > 0) || !std::isfinite(T))
        throw std::invalid_argument("Temperature must be positive and finite (K)");
}

void require_log_rate(long double value)
{
    if (!std::isfinite(value) && value != neg_inf)
        throw std::invalid_argument("Log thermal reverse coefficient must be finite or -infinity");
}

long double logadd(long double a, long double b)
{
    if (a == neg_inf) return b;
    if (b == neg_inf) return a;
    const long double hi = std::max(a, b);
    return hi + std::log1p(std::exp(-std::fabs(a-b)));
}

// Log of a positive truncated harmonic partition. z is inverse temperature
// and may be negative or exactly zero. No small-z cutoff is needed.
long double log_q(long double z, long double e, long double theta)
{
    if (e == 0) return neg_inf;
    if (!(e > 0 && theta > 0))
        throw std::domain_error("Positive partition energy and theta required");
    if (z == 0) return std::log(e/theta);
    if (z > 0)
        return std::log(-std::expm1(-e*z))
             - std::log(-std::expm1(-theta*z));
    return (e-theta)*(-z) + std::log(-std::expm1(e*z))
                          - std::log(-std::expm1(theta*z));
}

long double log_c(long double x, long double beta, long double d,
                  long double a, long double theta)
{
    const long double z = x - 5/d;
    if (a >= 0 && a <= d)
        return logadd(-a*beta + log_q(z-beta, a, theta),
                      -a*z + log_q(z, d-a, theta));
    const long double b = -a;
    if (a < 0 && b <= theta && d+b >= theta)
        return logadd((b-theta)*z + log_q(z, d+b-theta, theta),
                       b*beta + log_q(z-beta, theta-b, theta));
    throw std::domain_error("CVCV activation energy outside the positive-factor domain; no clipping applied");
}

long double log_arrhenius(long double T, const Reaction& r)
{
    return std::log(r.A) + r.B*std::log(T) - r.Ea_cal_mol/(R_CAL*T);
}

long double unit_log_base(Units unit)
{
    switch (unit) {
    case Units::CgsMol: return 0;
    case Units::SiMol: return -6*std::log(10.L);
    case Units::SiKmol: return -3*std::log(10.L);
    }
    throw std::invalid_argument("Unknown concentration unit");
}

long double log_concentration_product
(
    const std::array<int, species_count>& stoich,
    const std::array<double, species_count>& c
)
{
    long double total = 0;
    for (std::size_t i=0; i<species_count; ++i) {
        if (stoich[i]) {
            if (c[i] == 0) return neg_inf;
            total += stoich[i]*std::log(static_cast<long double>(c[i]));
        }
    }
    return total;
}

Progress subtract_positive_logs(long double f, long double b)
{
    if (f == b) return Progress{0, neg_inf};
    if (f == neg_inf) return Progress{-1, b};
    if (b == neg_inf) return Progress{1, f};
    const long double hi = std::max(f, b), diff = std::fabs(f-b);
    return Progress{f>b ? 1 : -1, hi + std::log(-std::expm1(-diff))};
}

Progress progress_impl(int number, double T, double Tv,
                       const std::array<double, species_count>& c,
                       long double log_kb_thermal, Units units, QctFit fit)
{
    require_temperature(T); require_temperature(Tv); require_log_rate(log_kb_thermal);
    for (std::size_t i=0; i<species_count; ++i)
        if (c[i] < 0 || !std::isfinite(c[i]))
            throw std::invalid_argument("Concentrations must be nonnegative and finite");
    const Reaction& r = reaction(number);
    long double log_m = 0;
    if (r.third_body) {
        long double m = 0;
        for (std::size_t i=0; i<species_count; ++i)
            m += c[i]*third_body_efficiency(number,i);
        if (m == 0) return Progress{0, neg_inf};
        log_m = std::log(m);
    }
    const long double f = forward_log_coefficient(number,T,Tv,units,fit)
                       + log_concentration_product(r.reactants,c) + log_m;
    const long double b = log_kb_thermal + backward_log_efficiency(number,T,Tv)
                       + log_concentration_product(r.products,c) + log_m;
    return subtract_positive_logs(f,b);
}

} // anonymous namespace

const Reaction& reaction(int number)
{
    if (number < 1 || number > static_cast<int>(reaction_count))
        throw std::out_of_range("Reaction number must be in 1.." + std::to_string(reaction_count));
    return reactions[number-1];
}

long double third_body_efficiency(int number, std::size_t i)
{
    if (number < 1 || number > static_cast<int>(reaction_count) || i >= species_count)
        throw std::out_of_range("Invalid efficiency index");
    return efficiencies[number-1][i];
}

const char* species_name(Species species)
{
    const std::size_t i=static_cast<std::size_t>(species);
    if (i >= species_count) throw std::out_of_range("Invalid species");
    return names[i];
}

Species species_from_name(const char* name)
{
    for (std::size_t i=0; i<species_count; ++i)
        if (std::strcmp(name,names[i])==0) return static_cast<Species>(i);
    throw std::invalid_argument("Unknown species");
}

const char* model_name(Model model)
{
    switch(model) { case Model::T:return "T";case Model::QCT:return "QCT";case Model::CVCV:return "CVCV"; }
    throw std::invalid_argument("Unknown model");
}

const char* range_name(Range range)
{
    switch(range) { case Range::Finite:return "finite";case Range::Zero:return "zero";
                   case Range::Underflow:return "underflow";case Range::Overflow:return "overflow"; }
    throw std::invalid_argument("Unknown range");
}

int kinetic_order(int number, Direction direction)
{
    const Reaction& r=reaction(number);
    const std::array<int,9>& side = direction==Direction::Forward ? r.reactants : r.products;
    int n=r.third_body ? 1 : 0;
    for(std::size_t i=0;i<species_count;++i) n+=side[i];
    return n;
}

long double log_coefficient_conversion(int number, Direction direction, Units from, Units to)
{
    return (kinetic_order(number,direction)-1)*(unit_log_base(to)-unit_log_base(from));
}

long double thermal_forward_log_coefficient(int number, double T, Units units)
{
    require_temperature(T);
    return log_arrhenius(T,reaction(number))
         + log_coefficient_conversion(number,Direction::Forward,Units::CgsMol,units);
}

long double cvcv_log_efficiency(double T, double Tv, Species active_species,
                               long double Ea_cal_mol)
{
    require_temperature(T); require_temperature(Tv);
    if (!std::isfinite(Ea_cal_mol)) throw std::invalid_argument("Nonfinite activation energy");
    const std::size_t i=static_cast<std::size_t>(active_species);
    if (i>=species_count || !(dissociation[i]>0 && wavenumbers[i]>0))
        throw std::invalid_argument("CVCV requires a molecular species in the published table");
    const long double d=dissociation[i]/R_J;
    const long double a=alpha_cvcv*Ea_cal_mol*4.184L/R_J;
    const long double theta=HC_OVER_K*wavenumbers[i];
    // Check parameter domain even at exact thermal equilibrium.
    if (!((a>=0 && a<=d) || (a<0 && -a<=theta && d-a>=theta)))
        throw std::domain_error("CVCV activation energy outside the positive-factor domain; no clipping applied");
    if (T==Tv) return 0;
    const long double beta=1/static_cast<long double>(T), x=1/static_cast<long double>(Tv);
    return log_q(beta,d,theta)-log_q(x,d,theta)
         + log_c(x,beta,d,a,theta)-log_c(beta,beta,d,a,theta);
}

long double qct_log_forward_coefficient(int number, double T, double Tv, QctFit fit)
{
    require_temperature(T); require_temperature(Tv);
    if(number<2 || number>4) throw std::invalid_argument("QCT applies only to forward reactions 2,3,4");
    const bool in_near_domain = 0.5*T<=Tv && Tv<=1.2*T;
    if(fit==QctFit::NearEquilibriumFit && !in_near_domain)
        throw std::domain_error("Near-equilibrium QCT fit requires 0.5*T <= Tv <= 1.2*T");
    // The paper explicitly switches columns at these inclusive endpoints.
    // Alternative fixed fits are exposed only for sensitivity comparisons.
    const bool near = fit==QctFit::NearEquilibriumFit
                   || (fit==QctFit::PaperPiecewise && in_near_domain);
    const long double xi_a = number==2 ? (near ? .162L:.307L)
                           : number==3 ? (near ? .071L:.155L)
                                       : (near ? .087L:.114L);
    const long double lnT=std::log(static_cast<long double>(T));
    const long double lnTv=std::log(static_cast<long double>(Tv));
    const Reaction& r=reaction(number);
    const long double a=log_arrhenius(std::exp((lnT+xi_a*lnTv)/(1+xi_a)),r);
    if(number!=4) return a;
    const long double xi_b=near ? .012L:.016L;
    const long double b=log_arrhenius(std::exp((lnT+xi_b*lnTv)/(1+xi_b)),r);
    return logadd(a,b)-std::log(2.L); // Mean of two RATES, not two temperatures.
}

long double forward_log_coefficient(int number, double T, double Tv, Units units, QctFit fit)
{
    require_temperature(T); require_temperature(Tv);
    const Reaction& r=reaction(number);
    long double result=log_arrhenius(T,r);
    if(r.forward_model==Model::QCT) result=qct_log_forward_coefficient(number,T,Tv,fit);
    else if(r.forward_model==Model::CVCV)
        result+=cvcv_log_efficiency(T,Tv,static_cast<Species>(r.forward_cvcv_species),r.Ea_cal_mol);
    return result+log_coefficient_conversion(number,Direction::Forward,Units::CgsMol,units);
}

long double backward_log_efficiency(int number, double T, double Tv)
{
    require_temperature(T); require_temperature(Tv);
    const Reaction& r=reaction(number);
    return r.backward_model==Model::CVCV
         ? cvcv_log_efficiency(T,Tv,static_cast<Species>(r.backward_cvcv_species),r.backward_cvcv_Ea_cal_mol)
         : 0;
}

long double backward_log_coefficient_mol(int n,double T,double Tv,LogThermalReverseMol kb)
{ require_log_rate(kb.value); return kb.value+backward_log_efficiency(n,T,Tv); }
long double backward_log_coefficient_kmol(int n,double T,double Tv,LogThermalReverseKmol kb)
{ require_log_rate(kb.value); return kb.value+backward_log_efficiency(n,T,Tv); }
long double backward_log_coefficient_cgs(int n,double T,double Tv,LogThermalReverseCgs kb)
{ require_log_rate(kb.value); return kb.value+backward_log_efficiency(n,T,Tv); }

Progress reaction_progress_mol(int n,double T,double Tv,const MolPerM3& c,LogThermalReverseMol kb,QctFit fit)
{ return progress_impl(n,T,Tv,c.values,kb.value,Units::SiMol,fit); }
Progress reaction_progress_kmol(int n,double T,double Tv,const KmolPerM3& c,LogThermalReverseKmol kb,QctFit fit)
{ return progress_impl(n,T,Tv,c.values,kb.value,Units::SiKmol,fit); }
Progress reaction_progress_cgs(int n,double T,double Tv,const MolPerCm3& c,LogThermalReverseCgs kb,QctFit fit)
{ return progress_impl(n,T,Tv,c.values,kb.value,Units::CgsMol,fit); }

Exponentiated exponentiate(long double log_value)
{
    if(log_value==neg_inf) return Exponentiated{0,Range::Zero};
    if(!std::isfinite(log_value)) throw std::invalid_argument("Nonfinite log coefficient");
    const long double max_log=std::log(static_cast<long double>(std::numeric_limits<double>::max()));
    if(log_value>max_log) return Exponentiated{std::numeric_limits<double>::infinity(),Range::Overflow};
    // Conversion to double is the only underflow; a logarithmic value is retained.
    const double value=static_cast<double>(std::exp(log_value));
    return Exponentiated{value,value==0 ? Range::Underflow : Range::Finite};
}

Exponentiated Progress::as_double() const
{
    if(sign==0) return Exponentiated{0,Range::Zero};
    Exponentiated x=exponentiate(log_abs); x.value*=sign; return x;
}

long double log_nonnegative(double value)
{
    if(value<0 || !std::isfinite(value)) throw std::invalid_argument("Expected nonnegative finite coefficient");
    return value==0 ? neg_inf : std::log(static_cast<long double>(value));
}

std::array<int,3> element_balance(int number)
{
    const Reaction& r=reaction(number); std::array<int,3> b={{0,0,0}};
    for(std::size_t i=0;i<species_count;++i)
        for(std::size_t j=0;j<3;++j) b[j]+=(r.products[i]-r.reactants[i])*elements[i][j];
    return b;
}

} // namespace hfoam_noneq
