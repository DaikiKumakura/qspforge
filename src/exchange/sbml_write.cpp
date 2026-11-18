// SBML export (spec 05 §5.3.3). R passes a flat export description; this
// file builds an SBML Level 3 Version 2 document with libSBML.

#include <sbml/SBMLTypes.h>

#include <map>
#include <memory>
#include <set>
#include <string>
#include <vector>

#include "errors.h"
#include "exchange/sbml_math.h"
#include "exchange/sbml_units.h"
#include "expression/parser.h"
#include "native.h"

namespace {

using qspforge::Error;
using qspforge::ErrorKind;

std::vector<std::string> strings(const cpp11::list& t, const char* col) {
  cpp11::strings v(t[col]);
  std::vector<std::string> out;
  for (R_xlen_t i = 0; i < v.size(); ++i) {
    out.push_back(v[i] == NA_STRING ? "" : std::string(v[i]));
  }
  return out;
}
std::vector<double> doubles(const cpp11::list& t, const char* col) {
  cpp11::doubles v(t[col]);
  return std::vector<double>(v.begin(), v.end());
}
std::vector<bool> flags(const cpp11::list& t, const char* col) {
  cpp11::logicals v(t[col]);
  std::vector<bool> out;
  for (R_xlen_t i = 0; i < v.size(); ++i) out.push_back(v[i] == TRUE);
  return out;
}

class Exporter {
 public:
  Exporter(SBMLDocument& doc) : doc_(doc), model_(*doc.createModel()) {}

  void run(const cpp11::list& spec) {
    model_.setId("model");
    const std::string name = cpp11::as_cpp<std::string>(spec["name"]);
    model_.setName(name);
    model_.setTimeUnits(unit_id(cpp11::as_cpp<std::string>(spec["time_unit"])));
    const std::string extent = cpp11::as_cpp<std::string>(spec["extent_unit"]);
    if (!extent.empty()) model_.setExtentUnits(unit_id(extent));

    cpp11::list c(spec["compartments"]), s(spec["species"]),
        p(spec["parameters"]), r(spec["reactions"]), o(spec["odes"]),
        u(spec["rules"]), e(spec["events"]);

    // Species flags first: math conversion needs them.
    const auto s_id = strings(s, "id");
    const auto s_comp = strings(s, "compartment");
    const auto s_hosu = flags(s, "hosu");
    for (std::size_t i = 0; i < s_id.size(); ++i) {
      compartment_of_[s_id[i]] = s_comp[i];
      hosu_[s_id[i]] = s_hosu[i];
    }
    context_.is_species = [this](const std::string& id) {
      return compartment_of_.count(id) > 0;
    };
    context_.compartment_of = [this](const std::string& id) {
      return compartment_of_.at(id);
    };
    context_.has_only_substance_units = [this](const std::string& id) {
      return hosu_.at(id);
    };

    const auto c_id = strings(c, "id"), c_unit = strings(c, "unit"),
               c_label = strings(c, "label");
    const auto c_volume = doubles(c, "volume");
    const auto c_const = flags(c, "constant");
    for (std::size_t i = 0; i < c_id.size(); ++i) {
      Compartment* comp = model_.createCompartment();
      comp->setId(c_id[i]);
      if (!c_label[i].empty()) comp->setName(c_label[i]);
      comp->setSpatialDimensions(3.0);
      comp->setSize(c_volume[i]);
      comp->setUnits(unit_id(c_unit[i]));
      comp->setConstant(c_const[i]);
    }

    const auto s_unit = strings(s, "amount_unit"),
               s_type = strings(s, "initial_type"),
               s_label = strings(s, "label");
    const auto s_initial = doubles(s, "initial");
    const auto s_boundary = flags(s, "boundary");
    for (std::size_t i = 0; i < s_id.size(); ++i) {
      Species* sp = model_.createSpecies();
      sp->setId(s_id[i]);
      if (!s_label[i].empty()) sp->setName(s_label[i]);
      sp->setCompartment(s_comp[i]);
      sp->setSubstanceUnits(unit_id(s_unit[i]));
      sp->setHasOnlySubstanceUnits(s_hosu[i]);
      sp->setBoundaryCondition(s_boundary[i]);
      sp->setConstant(false);
      if (s_type[i] == "amount") {
        sp->setInitialAmount(s_initial[i]);
      } else {
        sp->setInitialConcentration(s_initial[i]);
      }
    }

    const auto p_id = strings(p, "id"), p_unit = strings(p, "unit"),
               p_label = strings(p, "label");
    const auto p_value = doubles(p, "value");
    const auto p_const = flags(p, "constant");
    for (std::size_t i = 0; i < p_id.size(); ++i) {
      Parameter* par = model_.createParameter();
      par->setId(p_id[i]);
      if (!p_label[i].empty()) par->setName(p_label[i]);
      par->setValue(p_value[i]);
      par->setUnits(unit_id(p_unit[i]));
      par->setConstant(p_const[i]);
    }

    const auto r_id = strings(r, "id"), r_rate = strings(r, "rate"),
               r_label = strings(r, "label");
    const auto r_reversible = flags(r, "reversible");
    cpp11::list r_reactants(r["reactants"]), r_products(r["products"]);
    for (std::size_t i = 0; i < r_id.size(); ++i) {
      Reaction* rx = model_.createReaction();
      rx->setId(r_id[i]);
      if (!r_label[i].empty()) rx->setName(r_label[i]);
      rx->setReversible(r_reversible[i]);
      rx->setFast(false);
      add_refs(*rx, cpp11::list(r_reactants[i]), true);
      add_refs(*rx, cpp11::list(r_products[i]), false);
      KineticLaw* law = rx->createKineticLaw();
      set_math(*law, r_rate[i], "reaction '" + r_id[i] + "'");
    }

    const auto o_target = strings(o, "target"), o_rhs = strings(o, "rhs");
    for (std::size_t i = 0; i < o_target.size(); ++i) {
      RateRule* rule = model_.createRateRule();
      rule->setVariable(o_target[i]);
      set_math(*rule, o_rhs[i], "the ODE for '" + o_target[i] + "'");
    }

    const auto u_type = strings(u, "type"), u_target = strings(u, "target"),
               u_expr = strings(u, "expression");
    const auto u_amount = flags(u, "target_amount");
    for (std::size_t i = 0; i < u_type.size(); ++i) {
      const std::string expr =
          u_type[i] == "algebraic"
              ? u_expr[i]
              : target_expression(u_target[i], u_amount[i], u_expr[i]);
      const std::string where = "the " + u_type[i] + " rule for '" + u_target[i] + "'";
      if (u_type[i] == "assignment") {
        AssignmentRule* rule = model_.createAssignmentRule();
        rule->setVariable(u_target[i]);
        set_math(*rule, expr, where);
      } else if (u_type[i] == "initial") {
        InitialAssignment* ia = model_.createInitialAssignment();
        ia->setSymbol(u_target[i]);
        set_math(*ia, expr, where);
      } else {
        AlgebraicRule* rule = model_.createAlgebraicRule();
        set_math(*rule, expr, where);
      }
    }

    const auto e_id = strings(e, "id"), e_trigger = strings(e, "trigger");
    const auto e_delay = doubles(e, "delay"), e_priority = doubles(e, "priority");
    const auto e_initial = flags(e, "initial_value"),
               e_persistent = flags(e, "persistent"),
               e_values = flags(e, "use_values_from_trigger_time");
    cpp11::list e_assign(e["assignments"]);
    for (std::size_t i = 0; i < e_id.size(); ++i) {
      Event* ev = model_.createEvent();
      ev->setId(e_id[i]);
      ev->setUseValuesFromTriggerTime(e_values[i]);
      Trigger* trig = ev->createTrigger();
      trig->setInitialValue(e_initial[i]);
      trig->setPersistent(e_persistent[i]);
      set_math(*trig, e_trigger[i], "the trigger of event '" + e_id[i] + "'");
      Priority* pr = ev->createPriority();
      {
        std::unique_ptr<ASTNode> n(new ASTNode(AST_REAL));
        n->setValue(e_priority[i]);
        pr->setMath(n.get());
      }
      if (e_delay[i] > 0) {
        Delay* d = ev->createDelay();
        std::unique_ptr<ASTNode> n(new ASTNode(AST_REAL));
        n->setValue(e_delay[i]);
        d->setMath(n.get());
      }
      cpp11::list a(e_assign[i]);
      const auto a_target = strings(a, "target"), a_expr = strings(a, "expression");
      const auto a_amount = flags(a, "target_amount");
      for (std::size_t j = 0; j < a_target.size(); ++j) {
        EventAssignment* ea = ev->createEventAssignment();
        ea->setVariable(a_target[j]);
        set_math(*ea,
                 target_expression(a_target[j], a_amount[j], a_expr[j]),
                 "an assignment of event '" + e_id[i] + "'");
      }
    }
  }

 private:
  SBMLDocument& doc_;
  Model& model_;
  qspforge::WriteContext context_;
  std::map<std::string, std::string> compartment_of_;
  std::map<std::string, bool> hosu_;
  std::map<std::string, std::string> unit_ids_;  // qspforge string -> id
  std::set<std::string> used_ids_;

  // Wraps an assignment value: the symbol written is the species amount if
  // hasOnlySubstanceUnits, else its concentration.
  std::string target_expression(const std::string& target, bool amount,
                                const std::string& expr) const {
    auto it = hosu_.find(target);
    if (it == hosu_.end()) return expr;
    const std::string& comp = compartment_of_.at(target);
    if (it->second && !amount) return "(" + expr + ") * " + comp;
    if (!it->second && amount) return "(" + expr + ") / " + comp;
    return expr;
  }

  template <typename T>
  void set_math(T& element, const std::string& expression,
                const std::string& where) {
    std::unique_ptr<ASTNode> math;
    try {
      qspforge::AstPtr ast = qspforge::parse_expression(expression);
      math.reset(qspforge::expression_to_sbml_math(*ast, context_));
    } catch (const Error& err) {
      throw Error(err.kind(),
                  std::string(err.what()) + " (while writing " + where + ")",
                  "sbml", "", err.suggestion());
    }
    if (element.setMath(math.get()) != LIBSBML_OPERATION_SUCCESS) {
      throw Error(ErrorKind::kIo,
                  "libSBML rejected the math of " + where + ".", "sbml");
    }
  }

  void add_refs(Reaction& rx, const cpp11::list& refs, bool reactants) {
    const auto species = strings(refs, "species");
    const auto coef = doubles(refs, "coefficient");
    for (std::size_t i = 0; i < species.size(); ++i) {
      SpeciesReference* ref =
          reactants ? rx.createReactant() : rx.createProduct();
      ref->setSpecies(species[i]);
      ref->setStoichiometry(coef[i]);
      ref->setConstant(true);
    }
  }

  // Unit definition id for a qspforge unit string ("dimensionless" for "1").
  std::string unit_id(const std::string& unit) {
    if (unit.empty() || unit == "1") return "dimensionless";
    auto it = unit_ids_.find(unit);
    if (it != unit_ids_.end()) return it->second;
    std::string id = "unit";
    for (char ch : unit) {
      if (std::isalnum(static_cast<unsigned char>(ch))) {
        id += ch;
      } else if (ch == '/') {
        id += "_per_";
      } else if (ch == '*') {
        id += "_";
      } else if (ch == '^') {
        id += "p";
      }
    }
    while (used_ids_.count(id)) id += "_";
    used_ids_.insert(id);
    UnitDefinition* def = model_.createUnitDefinition();
    def->setId(id);
    for (const auto& comp : qspforge::string_to_sbml_units(unit)) {
      ::Unit* u = def->createUnit();
      u->setKind(comp.kind);
      u->setExponent(static_cast<double>(comp.exponent));
      u->setScale(comp.scale);
      u->setMultiplier(comp.multiplier);
    }
    unit_ids_[unit] = id;
    return id;
  }
};

}  // namespace

extern "C" {

SEXP qspforge_sbml_write_(SEXP spec_, SEXP path_) {
  return qspforge::guard([&]() -> SEXP {
    const std::string path = cpp11::as_cpp<std::string>(path_);
    SBMLDocument doc(3, 2);
    Exporter exporter(doc);
    exporter.run(cpp11::list(spec_));
    SBMLWriter writer;
    writer.setProgramName("qspforge");
    writer.setProgramVersion("0.0.0.9000");
    if (!writer.writeSBMLToFile(&doc, path)) {
      throw Error(ErrorKind::kIo,
                  "Could not write the SBML file '" + path + "'.", "sbml");
    }
    return R_NilValue;
  });
}

}  // extern "C"
