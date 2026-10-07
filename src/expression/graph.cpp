#include "expression/graph.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <set>

#include "errors.h"

namespace qspforge {

namespace {

constexpr double kLn10 = 2.302585092994045684017991454684364208;

std::uint64_t double_bits(double v) {
  std::uint64_t bits;
  std::memcpy(&bits, &v, sizeof(bits));
  return bits;
}

}  // namespace

double apply_op(Op op, double a, double b, double c) {
  switch (op) {
    case Op::kNeg:
      return -a;
    case Op::kAdd:
      return a + b;
    case Op::kSub:
      return a - b;
    case Op::kMul:
      return a * b;
    case Op::kDiv:
      return a / b;
    case Op::kPow:
      return std::pow(a, b);
    case Op::kExp:
      return std::exp(a);
    case Op::kLog:
      return std::log(a);
    case Op::kLog10:
      return std::log10(a);
    case Op::kSqrt:
      return std::sqrt(a);
    case Op::kAbs:
      return std::fabs(a);
    case Op::kFloor:
      return std::floor(a);
    case Op::kCeil:
      return std::ceil(a);
    case Op::kMin:
      if (std::isnan(a) || std::isnan(b)) {
        return std::numeric_limits<double>::quiet_NaN();
      }
      return b < a ? b : a;
    case Op::kMax:
      if (std::isnan(a) || std::isnan(b)) {
        return std::numeric_limits<double>::quiet_NaN();
      }
      return b > a ? b : a;
    case Op::kLt:
      return a < b ? 1.0 : 0.0;
    case Op::kLe:
      return a <= b ? 1.0 : 0.0;
    case Op::kGt:
      return a > b ? 1.0 : 0.0;
    case Op::kGe:
      return a >= b ? 1.0 : 0.0;
    case Op::kEq:
      return a == b ? 1.0 : 0.0;
    case Op::kNe:
      return a != b ? 1.0 : 0.0;
    case Op::kAnd:
      return (a != 0.0 && b != 0.0) ? 1.0 : 0.0;
    case Op::kOr:
      return (a != 0.0 || b != 0.0) ? 1.0 : 0.0;
    case Op::kNot:
      return a == 0.0 ? 1.0 : 0.0;
    case Op::kSelect:
      return a != 0.0 ? b : c;
    case Op::kConst:
    case Op::kVar:
      break;
  }
  throw Error(ErrorKind::kGeneric, "internal error: apply_op on a leaf");
}

// ---------------------------------------------------------------------------
// ExprGraph

int ExprGraph::add_node(const GraphNode& n) {
  if (optimize_) {
    const auto key = std::make_tuple(static_cast<int>(n.op), n.a, n.b, n.c,
                                     double_bits(n.value), n.slot);
    auto it = cache_.find(key);
    if (it != cache_.end()) return it->second;
    nodes_.push_back(n);
    const int id = static_cast<int>(nodes_.size()) - 1;
    cache_.emplace(key, id);
    return id;
  }
  nodes_.push_back(n);
  return static_cast<int>(nodes_.size()) - 1;
}

int ExprGraph::constant(double value) {
  GraphNode n;
  n.op = Op::kConst;
  n.value = value;
  return add_node(n);
}

int ExprGraph::variable(int slot) {
  GraphNode n;
  n.op = Op::kVar;
  n.slot = slot;
  return add_node(n);
}

int ExprGraph::unary(Op op, int a) {
  if (optimize_) {
    if (nodes_[a].op == Op::kConst) {
      return constant(apply_op(op, nodes_[a].value, 0.0, 0.0));
    }
    if (op == Op::kNeg && nodes_[a].op == Op::kNeg) {
      return nodes_[a].a;
    }
  }
  GraphNode n;
  n.op = op;
  n.a = a;
  return add_node(n);
}

int ExprGraph::binary(Op op, int a, int b) {
  if (optimize_) {
    if (nodes_[a].op == Op::kConst && nodes_[b].op == Op::kConst) {
      return constant(apply_op(op, nodes_[a].value, nodes_[b].value, 0.0));
    }
    if (op == Op::kMul && is_constant(b, 1.0)) return a;
    if (op == Op::kMul && is_constant(a, 1.0)) return b;
    if (op == Op::kDiv && is_constant(b, 1.0)) return a;
    if (op == Op::kSub && is_constant(b, 0.0)) return a;
  }
  GraphNode n;
  n.op = op;
  n.a = a;
  n.b = b;
  return add_node(n);
}

int ExprGraph::select(int condition, int if_true, int if_false) {
  if (optimize_ && nodes_[condition].op == Op::kConst) {
    return nodes_[condition].value != 0.0 ? if_true : if_false;
  }
  GraphNode n;
  n.op = Op::kSelect;
  n.a = condition;
  n.b = if_true;
  n.c = if_false;
  return add_node(n);
}

int ExprGraph::d_add(int a, int b) {
  if (is_constant(a, 0.0)) return b;
  if (is_constant(b, 0.0)) return a;
  return binary(Op::kAdd, a, b);
}

int ExprGraph::d_sub(int a, int b) {
  if (is_constant(b, 0.0)) return a;
  if (is_constant(a, 0.0)) return d_neg(b);
  return binary(Op::kSub, a, b);
}

int ExprGraph::d_mul(int a, int b) {
  if (is_constant(a, 0.0) || is_constant(b, 0.0)) return constant(0.0);
  if (is_constant(a, 1.0)) return b;
  if (is_constant(b, 1.0)) return a;
  return binary(Op::kMul, a, b);
}

int ExprGraph::d_div(int a, int b) {
  if (is_constant(a, 0.0)) return constant(0.0);
  if (is_constant(b, 1.0)) return a;
  return binary(Op::kDiv, a, b);
}

int ExprGraph::d_neg(int a) {
  if (is_constant(a, 0.0)) return constant(0.0);
  return unary(Op::kNeg, a);
}

int ExprGraph::derivative(int id, int slot) {
  const auto key = std::make_pair(id, slot);
  auto cached = derivative_cache_.find(key);
  if (cached != derivative_cache_.end()) return cached->second;

  const GraphNode n = nodes_[id];  // copy: nodes_ may grow
  int result;
  switch (n.op) {
    case Op::kConst:
      result = constant(0.0);
      break;
    case Op::kVar:
      result = constant(n.slot == slot ? 1.0 : 0.0);
      break;
    case Op::kNeg:
      result = d_neg(derivative(n.a, slot));
      break;
    case Op::kAdd:
      result = d_add(derivative(n.a, slot), derivative(n.b, slot));
      break;
    case Op::kSub:
      result = d_sub(derivative(n.a, slot), derivative(n.b, slot));
      break;
    case Op::kMul: {
      const int da = derivative(n.a, slot);
      const int db = derivative(n.b, slot);
      result = d_add(d_mul(da, n.b), d_mul(n.a, db));
      break;
    }
    case Op::kDiv: {
      // d(a/b) = da/b - a*db/(b*b)
      const int da = derivative(n.a, slot);
      const int db = derivative(n.b, slot);
      const int term1 = d_div(da, n.b);
      const int term2 = d_div(d_mul(n.a, db), d_mul(n.b, n.b));
      result = d_sub(term1, term2);
      break;
    }
    case Op::kPow: {
      const int da = derivative(n.a, slot);
      const int db = derivative(n.b, slot);
      if (is_constant(db, 0.0)) {
        // b * a^(b-1) * da
        const int bm1 = binary(Op::kSub, n.b, constant(1.0));
        result = d_mul(d_mul(n.b, binary(Op::kPow, n.a, bm1)), da);
      } else {
        // a^b * (db*log(a) + b*da/a)
        const int inner = d_add(d_mul(db, unary(Op::kLog, n.a)),
                                d_div(d_mul(n.b, da), n.a));
        result = d_mul(id, inner);
      }
      break;
    }
    case Op::kExp:
      result = d_mul(id, derivative(n.a, slot));
      break;
    case Op::kLog:
      result = d_div(derivative(n.a, slot), n.a);
      break;
    case Op::kLog10:
      result = d_div(derivative(n.a, slot),
                     d_mul(n.a, constant(kLn10)));
      break;
    case Op::kSqrt:
      result = d_div(derivative(n.a, slot), d_mul(constant(2.0), id));
      break;
    case Op::kAbs: {
      // Right-hand value at 0: sign(a) with sign(0) = +1.
      const int da = derivative(n.a, slot);
      if (is_constant(da, 0.0)) {
        result = da;
      } else {
        result = select(binary(Op::kGe, n.a, constant(0.0)), da, d_neg(da));
      }
      break;
    }
    case Op::kFloor:
    case Op::kCeil:
      result = constant(0.0);
      break;
    case Op::kMin:
    case Op::kMax: {
      // min: a < b ? da : db ; max: a > b ? da : db (ties take b).
      const int da = derivative(n.a, slot);
      const int db = derivative(n.b, slot);
      if (da == db) {
        result = da;
      } else {
        const Op cmp = n.op == Op::kMin ? Op::kLt : Op::kGt;
        result = select(binary(cmp, n.a, n.b), da, db);
      }
      break;
    }
    case Op::kSelect: {
      const int db = derivative(n.b, slot);
      const int dc = derivative(n.c, slot);
      result = (db == dc) ? db : select(n.a, db, dc);
      break;
    }
    default:  // comparisons and logical operators: piecewise constant
      result = constant(0.0);
      break;
  }
  derivative_cache_.emplace(key, result);
  return result;
}

std::vector<int> ExprGraph::slots_used(int root) const {
  std::vector<char> visited(nodes_.size(), 0);
  std::set<int> slots;
  std::vector<int> stack = {root};
  while (!stack.empty()) {
    const int id = stack.back();
    stack.pop_back();
    if (visited[id]) continue;
    visited[id] = 1;
    const GraphNode& n = nodes_[id];
    if (n.op == Op::kVar) slots.insert(n.slot);
    if (n.a >= 0) stack.push_back(n.a);
    if (n.b >= 0) stack.push_back(n.b);
    if (n.c >= 0) stack.push_back(n.c);
  }
  return std::vector<int>(slots.begin(), slots.end());
}

// ---------------------------------------------------------------------------
// Tape

Tape::Tape(const ExprGraph& graph, const std::vector<int>& outputs,
           const std::vector<bool>& static_slots) {
  const int n = graph.size();
  std::vector<char> needed(n, 0);
  std::vector<int> stack(outputs.begin(), outputs.end());
  while (!stack.empty()) {
    const int id = stack.back();
    stack.pop_back();
    if (needed[id]) continue;
    needed[id] = 1;
    const GraphNode& node = graph.node(id);
    if (node.a >= 0) stack.push_back(node.a);
    if (node.b >= 0) stack.push_back(node.b);
    if (node.c >= 0) stack.push_back(node.c);
  }

  // Node ids are topological; assign registers in id order.
  std::vector<int> reg(n, -1);
  std::vector<char> dynamic(n, 0);
  int next = 0;
  for (int id = 0; id < n; ++id) {
    if (!needed[id]) continue;
    const GraphNode& node = graph.node(id);
    bool is_dynamic;
    if (!graph.optimize()) {
      is_dynamic = true;
    } else if (node.op == Op::kConst) {
      is_dynamic = false;
    } else if (node.op == Op::kVar) {
      is_dynamic = !(node.slot < static_cast<int>(static_slots.size()) &&
                     static_slots[node.slot]);
    } else {
      is_dynamic = (node.a >= 0 && dynamic[node.a]) ||
                   (node.b >= 0 && dynamic[node.b]) ||
                   (node.c >= 0 && dynamic[node.c]);
    }
    dynamic[id] = is_dynamic ? 1 : 0;
    reg[id] = next++;
    Instruction ins{node.op,
                    reg[id],
                    node.a >= 0 ? reg[node.a] : -1,
                    node.b >= 0 ? reg[node.b] : -1,
                    node.c >= 0 ? reg[node.c] : -1,
                    node.value,
                    node.slot};
    if (is_dynamic) {
      dynamic_part_.push_back(ins);
    } else {
      static_part_.push_back(ins);
    }
  }
  n_registers_ = next;
  for (int id : outputs) output_registers_.push_back(reg[id]);
}

void Tape::run(const std::vector<Instruction>& program, const double* inputs,
               double* r) {
  for (const Instruction& ins : program) {
    switch (ins.op) {
      case Op::kConst:
        r[ins.dest] = ins.value;
        break;
      case Op::kVar:
        r[ins.dest] = inputs[ins.slot];
        break;
      default: {
        const double a = ins.a >= 0 ? r[ins.a] : 0.0;
        const double b = ins.b >= 0 ? r[ins.b] : 0.0;
        const double c = ins.c >= 0 ? r[ins.c] : 0.0;
        r[ins.dest] = apply_op(ins.op, a, b, c);
      }
    }
  }
}

void Tape::evaluate_static(const double* inputs, double* registers) const {
  run(static_part_, inputs, registers);
}

void Tape::evaluate(const double* inputs, double* registers) const {
  run(dynamic_part_, inputs, registers);
}

const char* op_name(Op op) {
  switch (op) {
    case Op::kConst: return "const";
    case Op::kVar: return "var";
    case Op::kNeg: return "neg";
    case Op::kAdd: return "+";
    case Op::kSub: return "-";
    case Op::kMul: return "*";
    case Op::kDiv: return "/";
    case Op::kPow: return "^";
    case Op::kExp: return "exp";
    case Op::kLog: return "log";
    case Op::kLog10: return "log10";
    case Op::kSqrt: return "sqrt";
    case Op::kAbs: return "abs";
    case Op::kFloor: return "floor";
    case Op::kCeil: return "ceiling";
    case Op::kMin: return "min";
    case Op::kMax: return "max";
    case Op::kLt: return "<";
    case Op::kLe: return "<=";
    case Op::kGt: return ">";
    case Op::kGe: return ">=";
    case Op::kEq: return "==";
    case Op::kNe: return "!=";
    case Op::kAnd: return "&&";
    case Op::kOr: return "||";
    case Op::kNot: return "!";
    case Op::kSelect: return "select";
  }
  return "?";
}

}  // namespace qspforge
