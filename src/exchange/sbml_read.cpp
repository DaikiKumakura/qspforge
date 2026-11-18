// SBML import (spec 05 §5.3.2, D-160).
//
// libSBML parses and converts the document (to Level 3 Version 2, function
// definitions expanded, local parameters promoted). This file maps the model
// to plain data that R turns into a qsp_model with the public constructors.

#include <sbml/SBMLTypes.h>
#include <sbml/conversion/ConversionProperties.h>

#include <cmath>
#include <cstdio>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <vector>

#include "errors.h"
#include "exchange/sbml_math.h"
#include "exchange/sbml_units.h"
#include "native.h"

namespace {

using qspforge::Error;
using qspforge::ErrorKind;

struct ReportRow {
  std::string element, id, action, reason;
};

struct Defaults {
  std::string substance, volume, time, other;  // empty = none (Q-03)
};

[[noreturn]] void io_error(const std::string& message,
                           const std::string& suggestion = "") {
  throw Error(ErrorKind::kIo, message, "sbml", "", suggestion);
}

std::string log_messages(const SBMLDocument& doc, unsigned int max = 5) {
  std::string out;
  unsigned int shown = 0;
  for (unsigned int i = 0; i < doc.getNumErrors() && shown < max; ++i) {
    const SBMLError* e = doc.getError(i);
    if (e->getSeverity() >= LIBSBML_SEV_ERROR) {
      out += "\n  - " + e->getMessage();
      while (!out.empty() && (out.back() == '\n' || out.back() == ' ')) {
        out.pop_back();
      }
      ++shown;
    }
  }
  return out;
}

std::string number_text(double v) {
  char buf[64];
  std::snprintf(buf, sizeof(buf), "%.17g", v);
  return buf;
}

class Importer {
 public:
  Importer(Model& model, const Defaults& defaults)
      : model_(model), defaults_(defaults) {}

  SEXP run(const std::string& file_label) {
    using namespace cpp11::literals;
    classify();

    cpp11::writable::strings c_id, c_unit, c_label;
    cpp11::writable::doubles c_volume;
    for (unsigned int i = 0; i < model_.getNumCompartments(); ++i) {
      const Compartment* c = model_.getCompartment(i);
      if (c->isSetSpatialDimensions() && c->getSpatialDimensionsAsDouble() != 3) {
        throw Error(ErrorKind::kIo,
                    "Compartment '" + c->getId() +
                        "' is not three-dimensional; only 3D compartments "
                        "are supported.",
                    "compartment", c->getId());
      }
      check_id(c->getId(), "compartment");
      c_id.push_back(c->getId());
      c_label.push_back(c->getName());
      c_unit.push_back(unit_of(c->getUnits(), model_.getVolumeUnits(),
                               defaults_.volume, "compartment", c->getId()));
      double volume = c->getSize();
      if (!c->isSetSize()) {
        if (!has_initial_value_source(c->getId())) {
          throw Error(ErrorKind::kIo,
                      "Compartment '" + c->getId() + "' has no size.",
                      "compartment", c->getId(),
                      "Set the size attribute or add an initial assignment.");
        }
        volume = 1.0;
        report("compartment", c->getId(), "placeholder",
               "size is set by an initial assignment or rule");
      }
      c_volume.push_back(volume);
    }

    cpp11::writable::strings s_id, s_compartment, s_unit, s_type, s_label;
    cpp11::writable::doubles s_initial;
    cpp11::writable::logicals s_boundary, s_hosu;
    for (unsigned int i = 0; i < model_.getNumSpecies(); ++i) {
      const Species* s = model_.getSpecies(i);
      check_id(s->getId(), "species");
      if (s->isSetConversionFactor()) {
        throw Error(ErrorKind::kIo,
                    "Species '" + s->getId() +
                        "' has a conversion factor, which is not supported.",
                    "species", s->getId());
      }
      s_id.push_back(s->getId());
      s_label.push_back(s->getName());
      s_compartment.push_back(s->getCompartment());
      s_boundary.push_back(s->getBoundaryCondition() || s->getConstant());
      s_hosu.push_back(s->getHasOnlySubstanceUnits());
      const std::string substance =
          unit_of(s->getSubstanceUnits(), model_.getSubstanceUnits(),
                  defaults_.substance, "species", s->getId());
      const Compartment* comp = model_.getCompartment(s->getCompartment());
      if (comp == nullptr) {
        throw Error(ErrorKind::kIo,
                    "Species '" + s->getId() + "' is in the unknown compartment '" +
                        s->getCompartment() + "'.",
                    "species", s->getId());
      }
      if (s->isSetInitialConcentration()) {
        s_type.push_back("concentration");
        s_initial.push_back(s->getInitialConcentration());
        const std::string volume =
            unit_of(comp->getUnits(), model_.getVolumeUnits(), defaults_.volume,
                    "compartment", comp->getId());
        s_unit.push_back("(" + substance + ")/(" + volume + ")");
      } else {
        s_type.push_back("amount");
        s_unit.push_back(substance);
        if (s->isSetInitialAmount()) {
          s_initial.push_back(s->getInitialAmount());
        } else {
          if (!has_initial_value_source(s->getId())) {
            throw Error(ErrorKind::kIo,
                        "Species '" + s->getId() + "' has no initial value.",
                        "species", s->getId(),
                        "Set initialAmount or initialConcentration, or add "
                        "an initial assignment.");
          }
          s_initial.push_back(0.0);
          report("species", s->getId(), "placeholder",
                 "initial value is set by an initial assignment or rule");
        }
      }
    }

    cpp11::writable::strings p_id, p_unit, p_label;
    cpp11::writable::doubles p_value;
    for (unsigned int i = 0; i < model_.getNumParameters(); ++i) {
      const Parameter* p = model_.getParameter(i);
      check_id(p->getId(), "parameter");
      p_id.push_back(p->getId());
      p_label.push_back(p->getName());
      p_unit.push_back(unit_of(p->getUnits(), "", defaults_.other, "parameter",
                               p->getId()));
      if (p->isSetValue()) {
        p_value.push_back(p->getValue());
      } else {
        if (!has_initial_value_source(p->getId())) {
          throw Error(ErrorKind::kIo,
                      "Parameter '" + p->getId() + "' has no value.",
                      "parameter", p->getId());
        }
        p_value.push_back(0.0);
        report("parameter", p->getId(), "placeholder",
               "value is set by an initial assignment or rule");
      }
    }

    // Reactions.
    cpp11::writable::strings r_id, r_equation, r_rate, r_label;
    for (unsigned int i = 0; i < model_.getNumReactions(); ++i) {
      const Reaction* r = model_.getReaction(i);
      check_id(r->getId(), "reaction");
      if (r->getFast()) {
        throw Error(ErrorKind::kIo,
                    "Reaction '" + r->getId() +
                        "' is marked fast, which is not supported.",
                    "reaction", r->getId());
      }
      if (!r->isSetKineticLaw() || !r->getKineticLaw()->isSetMath()) {
        throw Error(ErrorKind::kIo,
                    "Reaction '" + r->getId() + "' has no kinetic law.",
                    "reaction", r->getId());
      }
      r_id.push_back(r->getId());
      r_label.push_back(r->getName());
      r_equation.push_back(equation(*r));
      r_rate.push_back(qspforge::sbml_math_to_expression(
          r->getKineticLaw()->getMath(), math_context_,
          "the kinetic law of reaction '" + r->getId() + "'"));
      if (r->getReversible()) {
        report("reaction", r->getId(), "note",
               "marked reversible; the kinetic law is used as the net rate");
      }
    }

    // Rules.
    cpp11::writable::strings o_target, o_rhs, o_basis;
    cpp11::writable::strings u_type, u_target, u_expression;
    std::vector<const AlgebraicRule*> algebraic;
    for (unsigned int i = 0; i < model_.getNumRules(); ++i) {
      const Rule* rule = model_.getRule(i);
      if (rule->isRate()) {
        const std::string var = rule->getVariable();
        o_target.push_back(var);
        o_rhs.push_back(math(rule->getMath(), "the rate rule for '" + var + "'"));
        o_basis.push_back(species_.count(var)
                              ? (amount_species_.count(var) ? "amount"
                                                            : "concentration")
                              : "");
      } else if (rule->isAssignment()) {
        const std::string var = rule->getVariable();
        u_type.push_back("assignment");
        u_target.push_back(target_text(var));
        u_expression.push_back(
            math(rule->getMath(), "the assignment rule for '" + var + "'"));
      } else if (rule->isAlgebraic()) {
        algebraic.push_back(static_cast<const AlgebraicRule*>(rule));
      }
    }
    std::map<const AlgebraicRule*, std::string> alg_target =
        algebraic_targets(algebraic);
    for (const AlgebraicRule* rule : algebraic) {
      u_type.push_back("algebraic");
      u_target.push_back(alg_target.at(rule));
      u_expression.push_back(math(rule->getMath(), "an algebraic rule"));
    }
    for (unsigned int i = 0; i < model_.getNumInitialAssignments(); ++i) {
      const InitialAssignment* ia = model_.getInitialAssignment(i);
      const std::string var = ia->getSymbol();
      u_type.push_back("initial");
      u_target.push_back(target_text(var));
      u_expression.push_back(
          math(ia->getMath(), "the initial assignment for '" + var + "'"));
    }

    // Events.
    cpp11::writable::strings e_id, e_trigger;
    cpp11::writable::doubles e_delay, e_priority;
    cpp11::writable::logicals e_initial, e_persistent, e_values;
    cpp11::writable::list e_assignments;
    for (unsigned int i = 0; i < model_.getNumEvents(); ++i) {
      const Event* e = model_.getEvent(i);
      std::string id = e->getId();
      if (id.empty()) id = "event_" + std::to_string(i + 1);
      check_id(id, "event");
      if (!e->isSetTrigger() || !e->getTrigger()->isSetMath()) {
        throw Error(ErrorKind::kIo, "Event '" + id + "' has no trigger.",
                    "event", id);
      }
      e_id.push_back(id);
      const std::string trigger = math(e->getTrigger()->getMath(),
                                       "the trigger of event '" + id + "'");
      if (trigger.find("==") != std::string::npos ||
          trigger.find("!=") != std::string::npos) {
        throw Error(ErrorKind::kIo,
                    "The trigger of event '" + id +
                        "' tests equality, which is not supported.",
                    "event", id,
                    "Equality cannot be detected reliably during integration.");
      }
      e_trigger.push_back(trigger);
      e_initial.push_back(e->getTrigger()->getInitialValue());
      e_persistent.push_back(e->getTrigger()->getPersistent());
      e_values.push_back(!e->isSetUseValuesFromTriggerTime() ||
                         e->getUseValuesFromTriggerTime());
      e_delay.push_back(e->isSetDelay()
                            ? constant_number(e->getDelay()->getMath(),
                                              "the delay of event '" + id + "'")
                            : 0.0);
      e_priority.push_back(
          e->isSetPriority()
              ? constant_number(e->getPriority()->getMath(),
                                "the priority of event '" + id + "'")
              : 0.0);
      cpp11::writable::strings values, names;
      for (unsigned int j = 0; j < e->getNumEventAssignments(); ++j) {
        const EventAssignment* ea = e->getEventAssignment(j);
        names.push_back(target_text(ea->getVariable()));
        values.push_back(math(ea->getMath(), "an assignment of event '" + id + "'"));
      }
      values.names() = names;
      e_assignments.push_back(values);
    }

    for (unsigned int i = 0; i < model_.getNumConstraints(); ++i) {
      report("constraint", "", "skipped",
             "constraints are not evaluated during simulation");
    }

    std::string time_unit;
    if (model_.isSetTimeUnits()) {
      time_unit = qspforge::sbml_unit_to_string(model_, model_.getTimeUnits());
    } else if (!defaults_.time.empty()) {
      time_unit = defaults_.time;
    } else {
      throw Error(ErrorKind::kUnit,
                  "The SBML model does not declare time units.", "model", "",
                  "Set the timeUnits attribute of the model.");
    }

    cpp11::writable::strings rp_element, rp_id, rp_action, rp_reason;
    for (const auto& r : report_) {
      rp_element.push_back(r.element);
      rp_id.push_back(r.id);
      rp_action.push_back(r.action);
      rp_reason.push_back(r.reason);
    }

    std::string name = model_.getName();
    if (name.empty()) name = model_.getId();
    if (name.empty()) name = file_label;
    return cpp11::writable::list(
        {"name"_nm = cpp11::as_sexp(name.c_str()),
         "time_unit"_nm = cpp11::as_sexp(time_unit.c_str()),
         "compartments"_nm = cpp11::writable::list(
             {"id"_nm = c_id, "volume"_nm = c_volume, "unit"_nm = c_unit,
              "label"_nm = c_label}),
         "species"_nm = cpp11::writable::list(
             {"id"_nm = s_id, "compartment"_nm = s_compartment,
              "initial"_nm = s_initial, "unit"_nm = s_unit,
              "initial_type"_nm = s_type, "boundary"_nm = s_boundary,
              "label"_nm = s_label}),
         "parameters"_nm = cpp11::writable::list(
             {"id"_nm = p_id, "value"_nm = p_value, "unit"_nm = p_unit,
              "label"_nm = p_label}),
         "reactions"_nm = cpp11::writable::list(
             {"id"_nm = r_id, "reaction"_nm = r_equation, "rate"_nm = r_rate,
              "label"_nm = r_label}),
         "odes"_nm = cpp11::writable::list(
             {"target"_nm = o_target, "rhs"_nm = o_rhs, "basis"_nm = o_basis}),
         "rules"_nm = cpp11::writable::list(
             {"type"_nm = u_type, "target"_nm = u_target,
              "expression"_nm = u_expression}),
         "events"_nm = cpp11::writable::list(
             {"id"_nm = e_id, "trigger"_nm = e_trigger,
              "assignments"_nm = e_assignments, "delay"_nm = e_delay,
              "priority"_nm = e_priority, "initial_value"_nm = e_initial,
              "persistent"_nm = e_persistent,
              "use_values_from_trigger_time"_nm = e_values}),
         "report"_nm = cpp11::writable::list(
             {"element"_nm = rp_element, "id"_nm = rp_id,
              "action"_nm = rp_action, "reason"_nm = rp_reason})});
  }

 private:
  Model& model_;
  Defaults defaults_;
  qspforge::ReadContext math_context_;
  std::set<std::string> species_, amount_species_;
  std::set<std::string> initial_sources_;
  std::vector<ReportRow> report_;

  void report(const std::string& element, const std::string& id,
              const std::string& action, const std::string& reason) {
    report_.push_back({element, id, action, reason});
  }

  void check_id(const std::string& id, const char* what) {
    if (id.empty()) {
      throw Error(ErrorKind::kIo,
                  std::string("An SBML ") + what + " has no id.", what, "");
    }
    static const std::set<std::string> reserved = {
        "time", "pi",  "exp", "log",       "log10", "sqrt",
        "abs",  "floor", "ceiling", "pow", "min", "max",
        "piecewise", "amount", "TRUE", "FALSE"};
    if (reserved.count(id)) {
      throw Error(ErrorKind::kIo,
                  std::string("The SBML ") + what + " id '" + id +
                      "' is a reserved name in qspforge.",
                  what, id, "Rename it in the SBML file.");
    }
  }

  void classify() {
    for (unsigned int i = 0; i < model_.getNumSpecies(); ++i) {
      const Species* s = model_.getSpecies(i);
      species_.insert(s->getId());
      if (s->getHasOnlySubstanceUnits()) amount_species_.insert(s->getId());
    }
    math_context_.amount_species = amount_species_;
    for (unsigned int i = 0; i < model_.getNumInitialAssignments(); ++i) {
      initial_sources_.insert(model_.getInitialAssignment(i)->getSymbol());
    }
    for (unsigned int i = 0; i < model_.getNumRules(); ++i) {
      const Rule* r = model_.getRule(i);
      if (r->isAssignment() || r->isRate()) {
        initial_sources_.insert(r->getVariable());
      }
      if (r->isAlgebraic()) has_algebraic_ = true;
    }
  }

  bool has_initial_value_source(const std::string& id) const {
    return initial_sources_.count(id) > 0 || has_algebraic_;
  }
  bool has_algebraic_ = false;

  std::string target_text(const std::string& id) const {
    return amount_species_.count(id) ? "amount(" + id + ")" : id;
  }

  std::string math(const ASTNode* node, const std::string& where) const {
    return qspforge::sbml_math_to_expression(node, math_context_, where);
  }

  double constant_number(const ASTNode* node, const std::string& where) const {
    if (node != nullptr) {
      if (node->getType() == AST_INTEGER) return node->getInteger();
      if (node->getType() == AST_REAL || node->getType() == AST_REAL_E) {
        return node->getReal();
      }
      if (node->getType() == AST_NAME) {
        const Parameter* p = model_.getParameter(node->getName());
        if (p != nullptr && p->getConstant() && p->isSetValue()) {
          return p->getValue();
        }
      }
    }
    throw Error(ErrorKind::kIo,
                "Unsupported SBML math in " + where +
                    ": only a number or a constant parameter is supported.",
                "sbml");
  }

  std::string unit_of(const std::string& own, const std::string& model_default,
                      const std::string& harness_default, const char* element,
                      const std::string& id) const {
    const std::string& name = !own.empty() ? own : model_default;
    if (!name.empty()) {
      try {
        return qspforge::sbml_unit_to_string(model_, name);
      } catch (const Error& e) {
        throw Error(ErrorKind::kUnit,
                    std::string(e.what()) + " (" + element + " '" + id + "')",
                    element, id, e.suggestion());
      }
    }
    if (!harness_default.empty()) return harness_default;
    throw Error(ErrorKind::kUnit,
                std::string("The SBML ") + element + " '" + id +
                    "' has no units.",
                element, id,
                "qspforge checks units strictly: declare units on this "
                "element or set model-level default units.");
  }

  std::string equation(const Reaction& r) const {
    auto side = [&](bool reactants) {
      std::map<std::string, double> merged;
      std::vector<std::string> order;
      const unsigned int n =
          reactants ? r.getNumReactants() : r.getNumProducts();
      for (unsigned int i = 0; i < n; ++i) {
        const SpeciesReference* ref =
            reactants ? r.getReactant(i) : r.getProduct(i);
        if (!ref->isSetStoichiometry()) {
          throw Error(ErrorKind::kIo,
                      "A species reference in reaction '" + r.getId() +
                          "' has no stoichiometry.",
                      "reaction", r.getId());
        }
        if (ref->isSetId() || !ref->getConstant()) {
          if (!ref->getConstant()) {
            throw Error(ErrorKind::kIo,
                        "Reaction '" + r.getId() +
                            "' has a non-constant stoichiometry, which is not "
                            "supported.",
                        "reaction", r.getId());
          }
        }
        const std::string sp = ref->getSpecies();
        if (!merged.count(sp)) order.push_back(sp);
        merged[sp] += ref->getStoichiometry();
      }
      std::string out;
      for (const auto& sp : order) {
        if (!out.empty()) out += " + ";
        const double k = merged[sp];
        if (k != 1.0) out += number_text(k) + " ";
        out += sp;
      }
      return out;
    };
    const std::string lhs = side(true), rhs = side(false);
    if (lhs.empty() && rhs.empty()) {
      throw Error(ErrorKind::kIo,
                  "Reaction '" + r.getId() + "' has no reactants or products.",
                  "reaction", r.getId());
    }
    // "A ->", "-> B", "A -> B" (no trailing or leading blanks)
    std::string out = lhs.empty() ? "->" : lhs + " ->";
    if (!rhs.empty()) out += " " + rhs;
    return out;
  }

  // Variables that algebraic rules may determine.
  std::map<const AlgebraicRule*, std::string> algebraic_targets(
      const std::vector<const AlgebraicRule*>& rules) {
    std::map<const AlgebraicRule*, std::string> out;
    if (rules.empty()) return out;
    std::set<std::string> determined;
    for (unsigned int i = 0; i < model_.getNumRules(); ++i) {
      const Rule* r = model_.getRule(i);
      if (r->isAssignment() || r->isRate()) determined.insert(r->getVariable());
    }
    for (unsigned int i = 0; i < model_.getNumReactions(); ++i) {
      const Reaction* r = model_.getReaction(i);
      for (unsigned int j = 0; j < r->getNumReactants(); ++j) {
        determined.insert(r->getReactant(j)->getSpecies());
      }
      for (unsigned int j = 0; j < r->getNumProducts(); ++j) {
        determined.insert(r->getProduct(j)->getSpecies());
      }
    }
    std::set<std::string> free;
    for (unsigned int i = 0; i < model_.getNumSpecies(); ++i) {
      const Species* s = model_.getSpecies(i);
      if (!s->getConstant() && !s->getBoundaryCondition() &&
          !determined.count(s->getId())) {
        free.insert(s->getId());
      }
    }
    for (unsigned int i = 0; i < model_.getNumParameters(); ++i) {
      const Parameter* p = model_.getParameter(i);
      if (!p->getConstant() && !determined.count(p->getId())) free.insert(p->getId());
    }
    for (unsigned int i = 0; i < model_.getNumCompartments(); ++i) {
      const Compartment* c = model_.getCompartment(i);
      if (!c->getConstant() && !determined.count(c->getId())) free.insert(c->getId());
    }
    std::map<const AlgebraicRule*, std::set<std::string>> candidates;
    for (const AlgebraicRule* rule : rules) {
      std::set<std::string> names;
      std::vector<const ASTNode*> stack = {rule->getMath()};
      while (!stack.empty()) {
        const ASTNode* n = stack.back();
        stack.pop_back();
        if (n == nullptr) continue;
        if (n->getType() == AST_NAME && free.count(n->getName())) {
          names.insert(n->getName());
        }
        for (unsigned int k = 0; k < n->getNumChildren(); ++k) {
          stack.push_back(n->getChild(k));
        }
      }
      candidates[rule] = names;
    }
    std::set<std::string> taken;
    bool progress = true;
    while (progress && out.size() < rules.size()) {
      progress = false;
      for (const AlgebraicRule* rule : rules) {
        if (out.count(rule)) continue;
        std::vector<std::string> open;
        for (const auto& c : candidates[rule]) {
          if (!taken.count(c)) open.push_back(c);
        }
        if (open.size() == 1) {
          out[rule] = open[0];
          taken.insert(open[0]);
          progress = true;
        }
      }
    }
    if (out.size() < rules.size()) {
      throw Error(ErrorKind::kIo,
                  "The variable determined by an algebraic rule cannot be "
                  "identified uniquely.",
                  "rule", "",
                  "qspforge needs each algebraic rule to determine exactly "
                  "one variable that no other equation determines.");
    }
    return out;
  }
};

}  // namespace

extern "C" {

// defaults: NULL or list(substance, volume, time, other) of unit strings used
// only for elements without units (tests of the SBML Test Suite).
SEXP qspforge_sbml_read_(SEXP path_, SEXP defaults_) {
  return qspforge::guard([&]() -> SEXP {
    const std::string path = cpp11::as_cpp<std::string>(path_);
    Defaults defaults;
    if (defaults_ != R_NilValue) {
      cpp11::list d(defaults_);
      auto get = [&](const char* name) {
        return cpp11::as_cpp<std::string>(d[name]);
      };
      defaults.substance = get("substance");
      defaults.volume = get("volume");
      defaults.time = get("time");
      defaults.other = get("other");
    }

    SBMLReader reader;
    std::unique_ptr<SBMLDocument> doc(reader.readSBMLFromFile(path));
    if (!doc) io_error("Could not read the SBML file '" + path + "'.");
    if (doc->getNumErrors(LIBSBML_SEV_FATAL) > 0 ||
        doc->getNumErrors(LIBSBML_SEV_ERROR) > 0) {
      io_error("The SBML file '" + path + "' is invalid:" + log_messages(*doc));
    }
    if (doc->getModel() == nullptr) io_error("The SBML file has no model.");

    // `fast` exists only before Level 3 Version 2 and would be dropped by the
    // conversion, so it is checked on the original document.
    for (unsigned int i = 0; i < doc->getModel()->getNumReactions(); ++i) {
      const Reaction* r = doc->getModel()->getReaction(i);
      if (r->isSetFast() && r->getFast()) {
        io_error("Reaction '" + r->getId() +
                     "' is marked fast, which is not supported.",
                 "Rewrite the model without fast reactions.");
      }
    }

    if (doc->getLevel() != 3 || doc->getVersion() != 2) {
      if (!doc->setLevelAndVersion(3, 2, false)) {
        io_error("The SBML file (Level " + std::to_string(doc->getLevel()) +
                 " Version " + std::to_string(doc->getVersion()) +
                 ") could not be converted to Level 3 Version 2:" +
                 log_messages(*doc));
      }
    }
    for (const char* option : {"expandFunctionDefinitions",
                               "promoteLocalParameters"}) {
      ConversionProperties props;
      props.addOption(option, true);
      const int status = doc->convert(props);
      if (status != LIBSBML_OPERATION_SUCCESS) {
        io_error(std::string("libSBML conversion '") + option +
                 "' failed:" + log_messages(*doc));
      }
    }
    Importer importer(*doc->getModel(), defaults);
    return importer.run(path);
  });
}

}  // extern "C"
