// Optional adapter, built against the same JAGS SDK as the loaded rjags.
#define R_NO_REMAP
#include <Console.h>
#include <graph/AggNode.h>
#include <graph/DeterministicNode.h>
#include <graph/LinkNode.h>
#include <graph/StochasticNode.h>
#include <matrix/lapack.h>
#include <model/BUGSModel.h>
#include <model/NodeArraySubset.h>
#include <module/Module.h>
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>
#include <R_ext/Visibility.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using namespace jags;
using std::string;
using std::vector;

// A Dirichlet face depends only on which shapes are identically zero.
// Inspect the source of each shape, including slices and repeated aliases.
bool fixed_dirichlet_face(const StochasticNode *p) {
    const Node *shape = p->parents().at(0);
    for (unsigned long j = 0; j < p->length(); ++j) {
        const Node *source = shape;
        unsigned long at = j;
        if (const AggNode *a = dynamic_cast<const AggNode *>(shape)) {
            source = a->parents().at(j);
            at = a->offsets().at(j);
        }
        if (source->isFixed() || source->isObserved(at)) continue;
        // exp of a finite primitive coordinate is strictly positive.
        const LinkNode *link = dynamic_cast<const LinkNode *>(source);
        if (!(link && link->linkName() == "log" && link->parents().at(0)->isStochastic())) {
            const StochasticNode *s = dynamic_cast<const StochasticNode *>(source);
            if (!s || s->length() != 1 || !isSupportFixed(s)) return false;
            // These scalar laws have densities with no atom at zero, even
            // when zero is the declared lower endpoint (including truncation).
            static const std::set<string> continuous = {"dgamma", "dlnorm", "dexp", "dchisqr",
                "dweib", "df", "dbeta", "dnorm", "dt", "dunif"};
            if (!continuous.count(s->distribution()->name())) return false;
            double lo, hi;
            s->support(&lo, &hi, 1, 0);
            if (!(lo >= 0 && hi > lo)) return false;
        }
        if (!(source->value(0)[at] > 0) || !R_FINITE(source->value(0)[at]))
            throw std::runtime_error("Initialize the Dirichlet concentration inside its positive support");
    }
    return true;
}

struct Block {
    StochasticNode *node;
    string name, dist;
    vector<vector<string> > aliases;
    vector<double> value, lower, upper;
    vector<bool> structural_zero;
    vector<unsigned long> free;
    R_xlen_t start;
    bool fixed_support, discrete;

    Block(StochasticNode *s, string label, R_xlen_t offset)
        : node(s), name(label), dist(s->distribution()->name()),
          aliases(s->length()), value(s->value(0), s->value(0) + s->length()),
          lower(s->length()), upper(s->length()), start(offset),
          fixed_support(isSupportFixed(s)), discrete(s->isDiscreteValued()) {
        s->support(lower.data(), upper.data(), s->length(), 0);
        for (unsigned long j = 0; j < s->length(); ++j) {
            if (!s->isObserved(j)) free.push_back(j);
            if (dist == "ddirch") structural_zero.push_back(upper[j] == 0);
        }
    }
};

struct Step {
    Node *node;
    StochasticNode *stochastic;
    int block; // -1 for observed factors and deterministic nodes
};

struct Plan {
    BUGSModel *model;
    vector<Block> blocks;
    vector<Step> steps;
    vector<const StochasticNode *> observations, excluded;
    std::map<const Node *, string> names;
    R_xlen_t size;
    explicit Plan(BUGSModel *m) : model(m), size(0) {}
};

Console *console_from(SEXP pointer) {
    if (TYPEOF(pointer) != EXTPTRSXP ||
        R_ExternalPtrTag(pointer) != Rf_install("JAGS_CONSOLE_TAG") ||
        !R_ExternalPtrAddr(pointer))
        throw std::runtime_error("Expected a live rjags model");
    return static_cast<Console *>(R_ExternalPtrAddr(pointer));
}

void finalize(SEXP pointer) {
    delete static_cast<Plan *>(R_ExternalPtrAddr(pointer));
    R_ClearExternalPtr(pointer);
}

// Keep exactly the factors with an observed component and their ancestors.
// Normalized posterior-predictive branches integrate out, even when monitored.
void select_nodes(Plan &p) {
    std::set<const Node *> active;
    vector<const Node *> pending;
    for (StochasticNode *s : p.model->stochasticNodes()) {
        // A disconnected improper prior cannot be integrated to one either.
        const string &dist = s->distribution()->name();
        if (dist == "drw1" || dist == "dflat" ||
            dist == "dbt_jeffreys_location" || dist == "dbt_jeffreys_scale")
            throw std::runtime_error("An absolute marginal likelihood is unavailable for " +
                                     p.model->symtab().getName(s) + " (" + dist + ")");
        if (isObserved(s)) {
            p.observations.push_back(s);
            pending.push_back(s);
        }
    }
    while (!pending.empty()) {
        const Node *n = pending.back();
        pending.pop_back();
        if (active.insert(n).second)
            pending.insert(pending.end(), n->parents().begin(), n->parents().end());
    }
    // The compiler inserts parents before children, as required by JAGS's
    // own model initialization. Interleave deterministic updates and scores.
    for (Node *n : p.model->nodes()) {
        if (!active.erase(n)) {
            if (n->isStochastic()) p.excluded.push_back(static_cast<StochasticNode *>(n));
            continue;
        }
        for (const Node *parent : n->parents())
            if (active.count(parent))
                throw std::logic_error("The JAGS graph is not in dependency order");
        if (n->isConstant()) continue;
        if (n->isDeterministic()) {
            if (!n->isFixed()) p.steps.push_back({n, nullptr, -1});
            continue;
        }
        StochasticNode *s = static_cast<StochasticNode *>(n);
        const string &dist = s->distribution()->name();
        if ((dist == "dsum" || dist == "sum") && isObserved(s) &&
            !s->isDiscreteValued() &&
            std::any_of(s->parents().begin(), s->parents().end(),
                        [](const Node *parent) { return !parent->isFixed(); }))
            throw std::runtime_error("Observed continuous equality constraint at " +
                                     p.model->symtab().getName(s) +
                                     " requires an equivalent reparameterized model");
        int block = -1;
        if (isParameter(s)) {
            block = static_cast<int>(p.blocks.size());
            p.blocks.emplace_back(s, "", p.size);
            p.size += p.blocks.back().free.size();
        }
        p.steps.push_back({n, s, block});
    }
}

// Match every variable-array cell to its underlying node and offset. A
// deterministic BUGS alias can refer directly to a stochastic node or to
// an aggregate containing a slice of a multivariate node.
void find_aliases(Plan &p, Console *console) {
    std::map<const Node *, Block *> by_node;
    for (Block &b : p.blocks) by_node[b.node] = &b;
    for (const string &name : console->variableNames()) {
        NodeArray *array = p.model->symtab().getVariable(name);
        if (!array) continue;
        const SimpleRange &range = array->range();
        const vector<const Node *> cells = NodeArraySubset(array, Range()).allnodes();
        for (unsigned long i = 0; i < cells.size(); ++i) {
            const Node *node = cells[i];
            if (!node || (!node->isStochastic() && !dynamic_cast<const AggNode *>(node))) continue;
            vector<unsigned long> index = range.leftIndex(i);
            if (node->isStochastic() && !p.names.count(node)) {
                string label = name;
                if (range.length() > 1 && node->length() == 1) label += printIndex(index);
                else if (node->length() > 1) {
                    Range block_range = array->getRange(node);
                    if (!(block_range == range)) label += printRange(block_range);
                }
                p.names[node] = label;
            }
            if (node->isStochastic() && !by_node.count(node)) continue;
            if (node->length() > 1)
                node = array->getSubset(SimpleRange(index, index), *p.model);
            unsigned long offset = 0;
            if (const AggNode *agg = dynamic_cast<const AggNode *>(node)) {
                offset = agg->offsets().at(0);
                node = agg->parents().at(0);
            }
            auto owner = by_node.find(node);
            if (owner == by_node.end()) continue;
            vector<string> &names = owner->second->aliases.at(offset);
            if (range.length() == 1) names.push_back(name);
            names.push_back(name + printIndex(index));
        }
    }
    for (Block &b : p.blocks) {
        b.name = p.names.count(b.node) ? p.names.at(b.node) : p.model->symtab().getName(b.node);
        for (const auto &names : b.aliases)
            if (names.empty())
                throw std::runtime_error("No scalar JAGS name for a component of " + b.name);
    }
}

SEXP strings(const vector<string> &v) {
    SEXP out = PROTECT(Rf_allocVector(STRSXP, v.size()));
    for (size_t j = 0; j < v.size(); ++j)
        SET_STRING_ELT(out, j, Rf_mkChar(v[j].c_str()));
    UNPROTECT(1);
    return out;
}

SEXP doubles(const vector<double> &v) {
    SEXP out = Rf_allocVector(REALSXP, v.size());
    std::copy(v.begin(), v.end(), REAL(out));
    return out;
}

SEXP named_list(const vector<string> &names) {
    SEXP out = PROTECT(Rf_allocVector(VECSXP, names.size()));
    Rf_setAttrib(out, R_NamesSymbol, strings(names));
    UNPROTECT(1);
    return out;
}

// Workers rebuild every stochastic node, including predictive branches.
// LogicalNode has no public function accessor, and a call used to construct
// an index may never appear as a node. Return registered spellings so the R
// side can include every possible provider of a symbol in the model source.
void module_metadata(const Model &model, SEXP out) {
    std::set<const Distribution *> needed;
    for (const StochasticNode *s : model.stochasticNodes()) needed.insert(s->distribution());
    vector<string> names;
    for (const Module *m : Module::loadedModules()) names.push_back(m->name());
    SEXP symbols = PROTECT(named_list(names));
    std::set<string> required;
    size_t i = 0;
    for (const Module *m : Module::loadedModules()) {
        std::set<string> terms;
        for (const Function *f : m->functions()) {
            terms.insert(f->name());
            terms.insert(f->alias());
            if (const LinkFunction *link = dynamic_cast<const LinkFunction *>(f))
                terms.insert(link->linkName());
        }
        for (const Distribution *d : m->distributions()) {
            terms.insert(d->name());
            terms.insert(d->alias());
            if (needed.erase(d)) required.insert(m->name());
        }
        terms.erase("");
        SET_VECTOR_ELT(symbols, i++, strings(vector<string>(terms.begin(), terms.end())));
    }
    SET_VECTOR_ELT(out, 4, strings(vector<string>(required.begin(), required.end())));
    SET_VECTOR_ELT(out, 5, Rf_ScalarLogical(needed.empty()));
    SET_VECTOR_ELT(out, 6, symbols);
    UNPROTECT(1);
}

SEXP describe(const Block &b) {
    SEXP out = PROTECT(named_list({"name","dist","labels","aliases","dim","observed",
                                   "value","lower","upper","fixed_support","full_rank","discrete","fixed_face"}));
    SET_VECTOR_ELT(out, 0, Rf_mkString(b.name.c_str()));
    SET_VECTOR_ELT(out, 1, Rf_mkString(b.dist.c_str()));
    SEXP labels = PROTECT(Rf_allocVector(STRSXP, b.node->length()));
    SEXP aliases = PROTECT(Rf_allocVector(VECSXP, b.node->length()));
    SEXP observed = PROTECT(Rf_allocVector(LGLSXP, b.node->length()));
    string base = b.name.substr(0, b.name.find('['));
    for (unsigned long j = 0; j < b.node->length(); ++j) {
        const vector<string> &names = b.aliases[j];
        auto preferred = std::find_if(names.begin(), names.end(), [&base](const string &s) {
            return s == base || s.compare(0, base.size() + 1, base + "[") == 0;
        });
        const string &label = preferred == names.end() ? names.front() : *preferred;
        SET_STRING_ELT(labels, j, Rf_mkChar(label.c_str()));
        SET_VECTOR_ELT(aliases, j, strings(names));
        LOGICAL(observed)[j] = b.node->isObserved(j);
    }
    SET_VECTOR_ELT(out, 2, labels);
    SET_VECTOR_ELT(out, 3, aliases);
    SEXP dim = PROTECT(Rf_allocVector(INTSXP, b.node->dim().size()));
    std::copy(b.node->dim().begin(), b.node->dim().end(), INTEGER(dim));
    SET_VECTOR_ELT(out, 4, dim);
    SET_VECTOR_ELT(out, 5, observed);
    SET_VECTOR_ELT(out, 6, doubles(b.value));
    SET_VECTOR_ELT(out, 7, doubles(b.lower));
    SET_VECTOR_ELT(out, 8, doubles(b.upper));
    SET_VECTOR_ELT(out, 9, Rf_ScalarLogical(b.fixed_support));
    SET_VECTOR_ELT(out, 10, Rf_ScalarLogical(b.node->distribution()->fullRank()));
    SET_VECTOR_ELT(out, 11, Rf_ScalarLogical(b.discrete));
    SET_VECTOR_ELT(out, 12, Rf_ScalarLogical(b.dist == "ddirch"
        ? b.fixed_support || fixed_dirichlet_face(b.node) : NA_LOGICAL));
    UNPROTECT(5);
    return out;
}

// A caller-supplied discrete grid is an enumeration, never an implicit
// truncation. Test it against JAGS support while the node's parents have
// the candidate values (important for binomial sizes and truncation).
void check_cover(const Block &b, unsigned long j, R_xlen_t k,
                 const double *lo, const double *hi) {
    if (!lo || (ISNA(lo[k]) && ISNA(hi[k]))) return;
    if (!b.discrete || !R_FINITE(lo[k]) || !R_FINITE(hi[k]) ||
        std::ceil(b.lower[j]) < lo[k] || std::floor(b.upper[j]) > hi[k] ||
        !R_FINITE(b.lower[j]) || !R_FINITE(b.upper[j]))
        throw std::runtime_error("Discrete states do not cover the JAGS support of " + b.name);
}

bool valid_value(const Block &b) {
    if (b.dist == "ddirch") {
        double sum = 0;
        for (size_t j = 0; j < b.value.size(); ++j) {
            if (b.structural_zero[j] ? b.value[j] != 0 : !(b.value[j] > 0)) return false;
            sum += b.value[j];
        }
        if (std::abs(sum - 1) > 16 * std::numeric_limits<double>::epsilon() * b.value.size())
            return false;
    }
    if (b.dist == "dwish") {
        const int n = static_cast<int>(b.node->dim().at(0));
        for (int j = 0; j < n; ++j)
            for (int i = 0; i < j; ++i)
                if (b.value[i + n*j] != b.value[j + n*i]) return false;
        vector<double> copy(b.value);
        int info;
        jags_dpotrf("L", &n, copy.data(), &n, &info);
        if (info < 0) throw std::logic_error("Invalid Wishart matrix dimensions");
        if (info > 0) return false;
    }
    return true;
}

double score(Plan &p, const double *values, const double *lo, const double *hi) {
    double total = 0;
    for (const Step &s : p.steps) {
        if (!s.node->checkParentValues(0)) return R_NegInf;
        if (!s.stochastic) {
            static_cast<DeterministicNode *>(s.node)->deterministicSample(0);
            continue;
        }
        if (s.block >= 0) {
            Block &b = p.blocks[s.block];
            // JAGS treats the multinomial size as fixing the support, while
            // a category with zero probability has upper bound zero at this
            // particular parent state. Refresh it before testing a proposal.
            if (!b.fixed_support || b.dist == "dmulti") {
                b.node->support(b.lower.data(), b.upper.data(), b.node->length(), 0);
                for (size_t j = 0; j < b.structural_zero.size(); ++j)
                    if (b.structural_zero[j] != (b.upper[j] == 0))
                        throw std::runtime_error("The Dirichlet simplex face changes with the parameters at " + b.name);
            }
            for (size_t i = 0; i < b.free.size(); ++i)
                check_cover(b, b.free[i], b.start + i, lo, hi);
            for (size_t i = 0; i < b.free.size(); ++i) {
                unsigned long j = b.free[i];
                double x = values[b.start + i];
                if (!R_FINITE(x) || x < b.lower[j] || x > b.upper[j] ||
                    (b.discrete && std::floor(x) != x))
                    return R_NegInf;
                b.value[j] = x;
            }
            if (!valid_value(b)) return R_NegInf;
            b.node->setValue(b.value.data(), b.value.size(), 0);
        }
        const double ld = s.stochastic->logDensity(0, PDF_FULL);
        if (ld == R_NegInf) return ld;
        total += ld;
        if (!R_FINITE(total))
            throw std::runtime_error("Non-finite JAGS log density at " +
                                     p.model->symtab().getName(s.stochastic));
    }
    return total;
}
} // namespace

extern "C" SEXP bs_jags_plan(SEXP console_ptr) {
    char message[2048];
    try {
        Console *console = console_from(console_ptr);
        // The R interface supplies a private evaluator graph. getSubset()
        // caches scalar views of vector nodes in this graph's symbol table.
        BUGSModel *model = const_cast<BUGSModel *>(console->model());
        if (!model) throw std::runtime_error("Missing compiled JAGS model");
        std::unique_ptr<Plan> p(new Plan(model));
        select_nodes(*p);
        find_aliases(*p, console);
        SEXP out = PROTECT(named_list({"ptr","nodes","observations","excluded","modules","modules_complete","module_symbols"}));
        SEXP ptr = PROTECT(R_MakeExternalPtr(p.get(), Rf_install("bridgesampling_jags_plan"),
                                              console_ptr));
        R_RegisterCFinalizerEx(ptr, finalize, TRUE);
        Plan *plan = p.release();
        SET_VECTOR_ELT(out, 0, ptr);
        SEXP nodes = PROTECT(Rf_allocVector(VECSXP, plan->blocks.size()));
        for (size_t i = 0; i < plan->blocks.size(); ++i)
            SET_VECTOR_ELT(nodes, i, describe(plan->blocks[i]));
        SET_VECTOR_ELT(out, 1, nodes);
        vector<string> names;
        for (const StochasticNode *s : plan->observations)
            names.push_back(plan->names.count(s) ? plan->names.at(s) : model->symtab().getName(s));
        SEXP observations = PROTECT(named_list(names));
        for (size_t i = 0; i < plan->observations.size(); ++i) {
            const StochasticNode *s = plan->observations[i];
            SEXP values = PROTECT(Rf_allocVector(REALSXP, s->length()));
            for (unsigned long j = 0; j < s->length(); ++j)
                REAL(values)[j] = s->isObserved(j) ? s->value(0)[j] : NA_REAL;
            if (s->dim().size() > 1) {
                SEXP dim = PROTECT(Rf_allocVector(INTSXP, s->dim().size()));
                std::copy(s->dim().begin(), s->dim().end(), INTEGER(dim));
                Rf_setAttrib(values, R_DimSymbol, dim);
                UNPROTECT(1);
            }
            SET_VECTOR_ELT(observations, i, values);
            UNPROTECT(1);
        }
        SET_VECTOR_ELT(out, 2, observations);
        names.clear();
        for (const StochasticNode *s : plan->excluded)
            names.push_back(plan->names.count(s) ? plan->names.at(s) : model->symtab().getName(s));
        SET_VECTOR_ELT(out, 3, strings(names));
        module_metadata(*model, out);
        UNPROTECT(4);
        return out;
    } catch (const std::exception &e) {
        std::snprintf(message, sizeof(message), "%s", e.what());
    }
    Rf_error("%s", message);
}

extern "C" SEXP bs_jags_score(SEXP ptr, SEXP raw, SEXP covers) {
    char message[2048];
    try {
        if (TYPEOF(ptr) != EXTPTRSXP || R_ExternalPtrTag(ptr) != Rf_install("bridgesampling_jags_plan") ||
            !R_ExternalPtrAddr(ptr)) throw std::runtime_error("Invalid or expired JAGS evaluator");
        Plan *p = static_cast<Plan *>(R_ExternalPtrAddr(ptr));
        if (console_from(R_ExternalPtrProtected(ptr))->model() != p->model)
            throw std::runtime_error("The JAGS evaluator model has been recompiled");
        if (TYPEOF(raw) != REALSXP || XLENGTH(raw) != p->size)
            throw std::runtime_error("Wrong number or type of JAGS coordinate values");
        const double *lower = nullptr, *upper = nullptr;
        if (covers != R_NilValue) {
            if (TYPEOF(covers) != VECSXP || XLENGTH(covers) != 2)
                throw std::runtime_error("Expected two discrete cover bounds");
            SEXP lo = VECTOR_ELT(covers, 0), hi = VECTOR_ELT(covers, 1);
            if (TYPEOF(lo) != REALSXP || TYPEOF(hi) != REALSXP ||
                XLENGTH(lo) != p->size || XLENGTH(hi) != p->size)
                throw std::runtime_error("Discrete cover bounds do not match the JAGS coordinates");
            lower = REAL(lo);
            upper = REAL(hi);
        }
        return Rf_ScalarReal(score(*p, REAL(raw), lower, upper));
    } catch (const std::exception &e) {
        std::snprintf(message, sizeof(message), "%s", e.what());
    }
    Rf_error("%s", message);
}

extern "C" void attribute_visible R_init_bridge_jags(DllInfo *dll) {
    static const R_CallMethodDef methods[] = {
        {"bs_jags_plan", reinterpret_cast<DL_FUNC>(&bs_jags_plan), 1},
        {"bs_jags_score", reinterpret_cast<DL_FUNC>(&bs_jags_score), 3},
        {nullptr, nullptr, 0}
    };
    R_registerRoutines(dll, nullptr, methods, nullptr, nullptr);
    R_useDynamicSymbols(dll, FALSE);
    R_forceSymbols(dll, TRUE);
}
