// Mode-resolved Wu et al. (2025), Eqs. (5),(9)-(14).
// Skrebkov coefficients: Zidane et al. (2019), Table 3.
// DOI 10.1016/j.ijhydene.2018.12.149.
// Independent core: no OpenFOAM state or numerical clipping.
#ifndef HFOAM_WU2025_VT_HPP
#define HFOAM_WU2025_VT_HPP

#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <vector>

namespace hfoam_wu_vt {

struct Mode {
    long double theta;       // K, from the actual thermodynamic model
    long double degeneracy;
    int skrebkov_mode;       // H2O: 1 stretch, 2 bend, 3 stretch; other species: 1
};

struct Species {
    std::string name;
    long double mass;        // kg/kmol, numerically equal to g/mol
    std::vector<Mode> modes;
};

struct PairRate {
    long double C, D; // inverse tau = p_atm * exp(C + D*T^(-1/3))
};
typedef std::vector<std::vector<std::vector<PairRate>>> PairTable;

inline bool skrebkov_coefficients(const std::string& excited,
    int physical_mode, const std::string& collider,
    long double& A, long double& B)
{
    const bool light = collider == "H2" || collider == "H2O";
    const bool oxygen = collider == "O2";
    if (!light && !oxygen) return false;
    if (excited == "H2O") {
        if (physical_mode < 1 || physical_mode > 3)
            throw std::invalid_argument("H2O requires explicit physical mode 1, 2, or 3");
        if (physical_mode == 2) { A = light ? 9.07e-6L : 1.93e-5L; B = -4.47L; }
        else { A = light ? 2.43e-8L : 5.17e-8L; B = 74.10L; }
        return true;
    }
    if (excited == "OH") { A = light ? 7.50e-7L : 1.81e-6L; B = 30.60L; return true; }
    if (excited == "H2") { A = light ? 1.20e-10L : 2.40e-10L; B = light ? 100.00L : 101.00L; return true; }
    if (excited == "O2") { A = light ? 1.89e-9L : 1.00e-10L; B = light ? 49.50L : 138.00L; return true; }
    return false;
}

inline long double inverse_pair_tau(const Species& excited, const Mode& mode,
    const Species& collider, long double T, long double p_Pa)
{
    if (!(T > 0) || !(p_Pa > 0) || !(excited.mass > 0)
        || !(collider.mass > 0) || !(mode.theta > 0))
        throw std::invalid_argument("VT requires positive temperature, pressure, masses and mode theta");
    long double A = 0, B = 0;
    long double log_ptau = 0;
    const long double Tm13 = std::pow(T, -1.0L/3.0L);
    if (skrebkov_coefficients(excited.name, mode.skrebkov_mode, collider.name, A, B)) {
        log_ptau = std::log(A) + B*Tm13;
    } else {
        const long double mu = excited.mass*collider.mass/(excited.mass+collider.mass);
        const long double Amw = 1.16e-3L*std::sqrt(mu)*std::pow(mode.theta,4.0L/3.0L);
        log_ptau = Amw*(Tm13-0.015L*std::pow(mu,0.25L))-18.42L;
    }
    return (p_Pa/101325.0L)*std::exp(-log_ptau);
}

inline PairRate make_pair_rate(const Species& excited, const Mode& mode,
    const Species& collider)
{
    if (!(excited.mass > 0) || !(collider.mass > 0) || !(mode.theta > 0))
        throw std::invalid_argument("Invalid fixed VT pair data");
    long double A=0,B=0;
    PairRate out;
    if (skrebkov_coefficients(excited.name,mode.skrebkov_mode,collider.name,A,B)) {
        out.C=-std::log(A); out.D=-B;
    } else {
        const long double mu=excited.mass*collider.mass/(excited.mass+collider.mass);
        const long double Amw=1.16e-3L*std::sqrt(mu)*std::pow(mode.theta,4.0L/3.0L);
        const long double Bmw=0.015L*std::pow(mu,0.25L);
        out.C=18.42L+Amw*Bmw;out.D=-Amw;
    }
    return out;
}

inline PairTable cache_pairs(const std::vector<Species>& species)
{
    PairTable out(species.size());
    for(std::size_t s=0;s<species.size();++s) {
        out[s].resize(species[s].modes.size());
        for(std::size_t m=0;m<species[s].modes.size();++m) {
            out[s][m].reserve(species.size());
            for(std::size_t j=0;j<species.size();++j)
                out[s][m].push_back(make_pair_rate(species[s],species[s].modes[m],species[j]));
        }
    }
    return out;
}

inline long double inverse_pair_tau_cached(const PairRate& pair,
    long double Tm13,long double p_atm)
{
    return p_atm*std::exp(pair.C+pair.D*Tm13);
}

inline long double mode_energy(const Mode& mode, long double T,
    long double R_kmol, long double mass)
{
    if (!(T > 0) || !(mass > 0) || !(R_kmol > 0))
        throw std::invalid_argument("Invalid mode-energy state");
    return mode.degeneracy*R_kmol/mass*mode.theta/std::expm1(mode.theta/T);
}

inline std::vector<long double> mole_fractions(const std::vector<Species>& species,
    const std::vector<long double>& Y)
{
    if (species.size() != Y.size() || species.empty())
        throw std::invalid_argument("Species and mass fractions differ in size");
    std::vector<long double> X(Y.size());
    long double denom = 0;
    for (std::size_t j=0;j<Y.size();++j) {
        if (!(Y[j] >= 0) || !(species[j].mass > 0) || !std::isfinite(Y[j]))
            throw std::invalid_argument("Invalid species mass or negative/nonfinite mass fraction");
        X[j] = Y[j]/species[j].mass;
        denom += X[j];
    }
    if (!(denom > 0)) throw std::invalid_argument("No heavy-particle concentration");
    for (std::size_t j=0;j<X.size();++j) X[j] /= denom;
    return X;
}

inline std::vector<long double> species_sources(const std::vector<Species>& species,
    const std::vector<long double>& Y, long double rho, long double T,
    long double Tv, long double p_Pa, long double R_kmol)
{
    if (!(rho > 0) || !std::isfinite(rho) || !(T > 0) || !(Tv > 0) || !(p_Pa > 0))
        throw std::invalid_argument("Invalid VT thermodynamic state");
    const std::vector<long double> X = mole_fractions(species,Y);
    std::vector<long double> Q(species.size(),0);
    if (T == Tv) return Q;
    for (std::size_t s=0;s<species.size();++s) {
        if (Y[s] == 0) continue;
        for (std::size_t m=0;m<species[s].modes.size();++m) {
            const Mode& mode = species[s].modes[m];
            long double inverse_mix_tau = 0;
            for (std::size_t j=0;j<species.size();++j) {
                if (X[j] != 0)
                    inverse_mix_tau += X[j]*inverse_pair_tau(species[s],mode,species[j],T,p_Pa);
            }
            const long double de = mode_energy(mode,T,R_kmol,species[s].mass)
                                 - mode_energy(mode,Tv,R_kmol,species[s].mass);
            Q[s] += rho*Y[s]*de*inverse_mix_tau;
        }
        if (!std::isfinite(Q[s])) throw std::overflow_error("Nonfinite VT source");
    }
    return Q;
}

inline long double total_source(const std::vector<Species>& species,
    const std::vector<long double>& Y, long double rho, long double T,
    long double Tv, long double p_Pa, long double R_kmol)
{
    const std::vector<long double> Q = species_sources(species,Y,rho,T,Tv,p_Pa,R_kmol);
    long double total=0;
    for (std::size_t i=0;i<Q.size();++i) total += Q[i];
    return total;
}

inline std::vector<long double> species_sources_cached(const std::vector<Species>& species,
    const PairTable& pairs,const std::vector<long double>& Y,long double rho,long double T,
    long double Tv,long double p_Pa,long double R_kmol)
{
    if(!(T>0) || !(Tv>0) || !(p_Pa>0) || !(rho>0) || !std::isfinite(rho))
        throw std::invalid_argument("Invalid cached VT state");
    const std::vector<long double> X=mole_fractions(species,Y);
    const long double Tm13=std::pow(T,-1.0L/3.0L), p_atm=p_Pa/101325.0L;
    std::vector<long double> Q(species.size(),0);
    if(T==Tv)return Q;
    for(std::size_t s=0;s<species.size();++s) {
        if(Y[s]==0)continue;
        for(std::size_t m=0;m<species[s].modes.size();++m) {
            long double rate=0;
            for(std::size_t j=0;j<species.size();++j)
                if(X[j]!=0)rate+=X[j]*inverse_pair_tau_cached(pairs[s][m][j],Tm13,p_atm);
            const Mode& mode=species[s].modes[m];
            const long double de=mode_energy(mode,T,R_kmol,species[s].mass)-mode_energy(mode,Tv,R_kmol,species[s].mass);
            Q[s]+=rho*Y[s]*de*rate;
        }
        if(!std::isfinite(Q[s]))throw std::overflow_error("Nonfinite cached VT source");
    }
    return Q;
}

inline long double total_source_cached(const std::vector<Species>& species,
    const PairTable& pairs,const std::vector<long double>& Y,long double rho,long double T,
    long double Tv,long double p_Pa,long double R_kmol)
{
    const std::vector<long double> Q=species_sources_cached(species,pairs,Y,rho,T,Tv,p_Pa,R_kmol);
    long double total=0;
    for(std::size_t i=0;i<Q.size();++i)total+=Q[i];
    return total;
}

} // namespace hfoam_wu_vt
#endif
