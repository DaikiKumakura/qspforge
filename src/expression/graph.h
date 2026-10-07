// Expression graph, symbolic differentiation and evaluation tape
// (spec 06 §6.4, D-193).
//
// ExprGraph is a DAG whose nodes are created children-first, so node ids are
// a topological order. With optimisation enabled, identical nodes are shared
// (hash-consing, i.e. common subexpressions are computed once) and nodes
// whose children are all constants are folded with the same arithmetic the
// tape uses. Only rewrites that are exact for every IEEE double are applied
// (x*1, 1*x, x/1, x-0, -(-x), select on a constant condition), so results
// are bit-identical with and without optimisation.
//
// Variables are slots of an input vector; the caller decides what each slot
// means (time, state amounts, parameters, ...).

#ifndef QSPFORGE_EXPRESSION_GRAPH_H
#define QSPFORGE_EXPRESSION_GRAPH_H

#include <cmath>
#include <cstdint>
#include <map>
#include <string>
#include <tuple>
#include <unordered_map>
#include <vector>

namespace qspforge {

enum class Op : std::uint8_t {
  kConst,
  kVar,
  kNeg,
  kAdd,
  kSub,
  kMul,
  kDiv,
  kPow,
  kExp,
  kLog,
  kLog10,
  kSqrt,
  kAbs,
  kFloor,
  kCeil,
  kMin,
  kMax,
  kLt,
  kLe,
  kGt,
  kGe,
  kEq,
  kNe,
  kAnd,
  kOr,
  kNot,
  kSelect  // a ? b : c
};

struct GraphNode {
  Op op;
  int a = -1;
  int b = -1;
  int c = -1;
  double value = 0.0;  // kConst
  int slot = -1;       // kVar
};

// Applies a non-leaf operation to evaluated operands (shared by constant
// folding and the tape so both produce identical bits).
double apply_op(Op op, double a, double b, double c);

class ExprGraph {
 public:
  explicit ExprGraph(bool optimize = true) : optimize_(optimize) {}

  int constant(double value);
  int variable(int slot);
  int unary(Op op, int a);
  int binary(Op op, int a, int b);
  int select(int condition, int if_true, int if_false);

  // d(node)/d(slot), built symbolically.
  int derivative(int node, int slot);

  const GraphNode& node(int id) const { return nodes_[id]; }
  int size() const { return static_cast<int>(nodes_.size()); }
  bool optimize() const { return optimize_; }

  bool is_constant(int id, double value) const {
    return nodes_[id].op == Op::kConst && nodes_[id].value == value &&
           !(value == 0.0 && std::signbit(nodes_[id].value));
  }

  // Slots each of the given nodes depends on (sorted, unique).
  std::vector<int> slots_used(int node) const;

 private:
  bool optimize_;
  std::vector<GraphNode> nodes_;
  std::map<std::tuple<int, int, int, int, std::uint64_t, int>, int> cache_;
  std::map<std::pair<int, int>, int> derivative_cache_;

  int add_node(const GraphNode& n);

  // Constructors used by differentiation: always drop exact zero / one
  // operands so derivatives stay small (part of the derivative definition,
  // independent of the optimisation flag).
  int d_add(int a, int b);
  int d_sub(int a, int b);
  int d_mul(int a, int b);
  int d_div(int a, int b);
  int d_neg(int a);
};

// Linear evaluation program for a set of output nodes.
//
// Instructions are split into a run-constant part (depends only on slots
// marked static, e.g. parameters) evaluated by `evaluate_static`, and a
// dynamic part evaluated by `evaluate`. With optimisation disabled every
// instruction is dynamic.
class Tape {
 public:
  Tape() = default;
  Tape(const ExprGraph& graph, const std::vector<int>& outputs,
       const std::vector<bool>& static_slots);

  int n_registers() const { return n_registers_; }
  int n_outputs() const { return static_cast<int>(output_registers_.size()); }
  std::size_t n_static_instructions() const { return static_part_.size(); }
  std::size_t n_dynamic_instructions() const { return dynamic_part_.size(); }

  // `registers` must have n_registers() entries; the static part must be
  // evaluated before `evaluate` whenever static slots change.
  void evaluate_static(const double* inputs, double* registers) const;
  void evaluate(const double* inputs, double* registers) const;
  double output(const double* registers, int i) const {
    return registers[output_registers_[i]];
  }

 private:
  struct Instruction {
    Op op;
    int dest;
    int a;
    int b;
    int c;
    double value;
    int slot;
  };
  std::vector<Instruction> static_part_;
  std::vector<Instruction> dynamic_part_;
  std::vector<int> output_registers_;
  int n_registers_ = 0;

  static void run(const std::vector<Instruction>& program,
                  const double* inputs, double* registers);
};

const char* op_name(Op op);

}  // namespace qspforge

#endif  // QSPFORGE_EXPRESSION_GRAPH_H
