#include "model/spec.h"

#include <string>

#include "model/symbols.h"

namespace qspforge {

namespace {

// Columnar list access helpers. Every table is a named list of equal-length
// vectors.
cpp11::list table(const cpp11::list& spec, const char* name) {
  return cpp11::list(spec[name]);
}

std::string str(const cpp11::list& t, const char* col, R_xlen_t i) {
  cpp11::strings v(t[col]);
  if (v[i] == NA_STRING) return "";
  return std::string(v[i]);
}

double num(const cpp11::list& t, const char* col, R_xlen_t i) {
  cpp11::doubles v(t[col]);
  return v[i];
}

bool flag(const cpp11::list& t, const char* col, R_xlen_t i) {
  cpp11::logicals v(t[col]);
  return v[i] == TRUE;
}

R_xlen_t rows(const cpp11::list& t, const char* key_col) {
  return cpp11::strings(t[key_col]).size();
}

}  // namespace

ModelSpec model_spec_from_r(SEXP spec_) {
  cpp11::list spec(spec_);
  ModelSpec out;
  out.time_unit = cpp11::as_cpp<std::string>(spec["time_unit"]);
  out.symbols = symbol_table_from_r(spec["table"]);
  out.lenient = symbol_table_lenient(spec["table"]);

  cpp11::list c = table(spec, "compartments");
  for (R_xlen_t i = 0; i < rows(c, "id"); ++i) {
    out.compartments.push_back({str(c, "id", i), num(c, "volume", i)});
  }

  cpp11::list s = table(spec, "species");
  for (R_xlen_t i = 0; i < rows(s, "id"); ++i) {
    out.species.push_back({str(s, "id", i), str(s, "compartment", i),
                           num(s, "initial", i),
                           flag(s, "initial_is_amount", i),
                           flag(s, "nonnegative", i), flag(s, "boundary", i)});
  }

  cpp11::list st = table(spec, "states");
  for (R_xlen_t i = 0; i < rows(st, "id"); ++i) {
    out.states.push_back(
        {str(st, "id", i), num(st, "initial", i), flag(st, "nonnegative", i)});
  }

  cpp11::list p = table(spec, "parameters");
  for (R_xlen_t i = 0; i < rows(p, "id"); ++i) {
    out.parameters.push_back({str(p, "id", i), num(p, "value", i)});
  }

  cpp11::list o = table(spec, "odes");
  for (R_xlen_t i = 0; i < rows(o, "target"); ++i) {
    out.odes.push_back({str(o, "target", i), str(o, "kind", i),
                        str(o, "basis", i), str(o, "rhs", i),
                        str(o, "expected", i)});
  }

  cpp11::list r = table(spec, "rules");
  for (R_xlen_t i = 0; i < rows(r, "target"); ++i) {
    out.rules.push_back({str(r, "target", i), flag(r, "target_amount", i),
                         str(r, "type", i), str(r, "expression", i),
                         str(r, "expected", i)});
  }

  cpp11::list rx = table(spec, "reactions");
  cpp11::list stoich(rx["stoichiometry"]);
  for (R_xlen_t i = 0; i < rows(rx, "id"); ++i) {
    ReactionSpec reaction{str(rx, "id", i),
                          str(rx, "basis", i),
                          str(rx, "compartment", i),
                          str(rx, "expected", i),
                          str(rx, "forward", i),
                          str(rx, "reverse", i),
                          {}};
    cpp11::list sto(stoich[i]);
    cpp11::strings sp(sto["species"]);
    cpp11::doubles coef(sto["coefficient"]);
    cpp11::doubles factor(sto["factor"]);
    cpp11::doubles reactant(sto["reactant"]);
    cpp11::doubles product(sto["product"]);
    for (R_xlen_t j = 0; j < sp.size(); ++j) {
      reaction.stoichiometry.push_back(
          {std::string(sp[j]), coef[j], factor[j], reactant[j], product[j]});
    }
    out.reactions.push_back(reaction);
  }

  cpp11::list e = table(spec, "events");
  cpp11::list assigns(e["assignments"]);
  for (R_xlen_t i = 0; i < rows(e, "id"); ++i) {
    EventSpec event{str(e, "id", i),
                    str(e, "trigger", i),
                    num(e, "delay", i),
                    num(e, "priority", i),
                    flag(e, "trigger_initial_value", i),
                    flag(e, "persistent", i),
                    flag(e, "use_values_from_trigger_time", i),
                    flag(e, "values_at_trigger", i),
                    {}};
    cpp11::list a(assigns[i]);
    for (R_xlen_t j = 0; j < rows(a, "target"); ++j) {
      event.assignments.push_back(
          {str(a, "target", j), flag(a, "target_amount", j),
           str(a, "expression", j), str(a, "expected", j)});
    }
    out.events.push_back(event);
  }

  cpp11::list ob = table(spec, "observables");
  for (R_xlen_t i = 0; i < rows(ob, "id"); ++i) {
    out.observables.push_back(
        {str(ob, "id", i), str(ob, "expression", i), str(ob, "unit", i)});
  }

  cpp11::strings outputs(spec["outputs"]);
  for (R_xlen_t i = 0; i < outputs.size(); ++i) {
    out.outputs.push_back(std::string(outputs[i]));
  }

  out.doses = doses_from_r(spec["doses"]);
  return out;
}

std::vector<DoseSpec> doses_from_r(SEXP doses_) {
  cpp11::list d(doses_);
  std::vector<DoseSpec> out;
  for (R_xlen_t i = 0; i < rows(d, "target"); ++i) {
    out.push_back({str(d, "target", i), num(d, "time", i), num(d, "amount", i),
                   flag(d, "infusion", i), num(d, "rate", i),
                   num(d, "end_time", i)});
  }
  return out;
}

}  // namespace qspforge
