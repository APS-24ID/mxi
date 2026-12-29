// .rflx: one HDF5 file holding an experiment list, a reflection table, or both,
// in dxtbx-h5's layout (github.com/graeme-winter/dxtbx-h5, docs/HANDOVER.md,
// Part 1), mxi's primary format (docs/rflx.md).
//
// The experiment list at /experiments is the JSON tree an .expt holds, mapped
// into HDF5 losslessly -- so it is read into the json::Value an .expt reads
// into, and experiments_from_json makes the models from it as it does from
// JSON. The reflections at /reflections/{n}, each a table, read into the Table
// a msgpack .refl reads into, every column's type its DIALS name. So a program
// given a .rflx works on exactly what it would have from the DIALS pair.

#ifndef MXI_RFLX_HH
#define MXI_RFLX_HH

#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include "args.hh"
#include "json.hh"
#include "refl.hh"

namespace mxi {
namespace rflx {

class Error : public std::runtime_error {
public:
  using std::runtime_error::runtime_error;
};

//: Whether the file at `path` is HDF5, by its eight-byte signature -- which a
//: .rflx is and an .expt, JSON, and a .refl, msgpack, are not.
bool is_hdf5(const std::string &path);

//: The file's experiment list, as the JSON tree an .expt holds; none if the
//: file has no /experiments.
std::optional<json::Value> read_experiments(const std::string &path);

//: The file's reflections, every table group under /reflections joined in
//: order, each row's experiment its `id`; none if the file has none. Columns
//: of types mxi's tables have no place for -- float32, uint8, strings -- are
//: left out, and named in `skipped` if given.
std::optional<Table>
read_reflections(const std::string &path,
                 std::vector<std::string> *skipped = nullptr);

//: Whether the file is a .rflx holding an experiment list: HDF5 with
//: /experiments -- which an NXmx master, HDF5 with /entry, is not.
bool has_experiments(const std::string &path);

//: A program's inputs, the experiment list then the reflections: one .rflx
//: standing for both, as the same path twice; anything else as it is.
std::vector<std::string> as_pair(const std::vector<std::string> &inputs);

//: Where a program writes (docs/rflx.md): one .rflx, or the DIALS pair.
//: Nothing named: <step>.rflx. -o or --output by its extension -- .rflx that
//: file; .expt or .json the experiment list; anything else, .refl, the
//: reflections -- and --output-expt, --output-refl: the pair, any half not
//: named under its old default, <step>.expt or <step>.refl, so that a script
//: naming its outputs writes what it always wrote.
struct Outputs {
  std::string rflx; //: the .rflx, or empty
  std::string expt; //: the pair's halves, or empty
  std::string refl;
};
Outputs outputs(const Arguments &args, const std::string &step);

//: Writes them: into the .rflx, or the pair as the programs always wrote it --
//: the experiment list as JSON, the reflections as msgpack. Either half may be
//: absent, as for mxi_import's experiments alone.
void write_outputs(const Outputs &out, const json::Value *experiments,
                   const Table *reflections, const std::string &creator,
                   const json::Value *summary = nullptr);

//: "indexed.rflx", or "indexed.expt and indexed.refl": for "Wrote ...".
std::string describe(const Outputs &out, bool experiments = true,
                     bool reflections = true);

//: Writes a .rflx holding either or both, replacing any file at `path`.
//: `creator` names the program, for the root attribute of that name. Every
//: column of the table is written, or the write refused: a column of a type
//: the format has no place for is named in the error.
//: `compress`: gzip and shuffle, as dxtbx-h5 writes, for files kept or sent
//: -- mxi_convert's; not for the programs' own, where on one thread it cost
//: more than the work it saved (docs/rflx.md).
void write(const std::string &path, const json::Value *experiments,
           const Table *reflections, const std::string &creator,
           bool compress = false, const json::Value *summary = nullptr);

//: The processing's summary, if the file has one: `/summary`, a dictionary
//: whose `steps` are each program's figures and tables in the order they ran,
//: carried from file to file (docs/output.md). Written beside the experiments
//: and reflections, in the same encoding.
std::optional<json::Value> read_summary(const std::string &path);

//: The program that wrote the file -- its root attribute "creator", as write()
//: sets it: "mxi_find", "mxi_correlation" -- or "" where it has none.
std::string read_creator(const std::string &path);

//: Files handed from one program to the next in this process, not through the
//: disk (mxi process): while one of these exists, a .rflx it has been told to
//: expect is kept in memory when it is written, and every reader here -- and
//: read_experiments and read_reflections, which come here -- gives what the
//: file would. What is kept is what a file keeps: a column a .rflx has no place
//: for is refused the same. One at a time.
class Handover {
public:
  Handover();
  ~Handover(); //: What it holds is let go, written or not.
  Handover(const Handover &) = delete;
  Handover &operator=(const Handover &) = delete;

  //: The next file written to `path` is kept; and written to disk as well if
  //: `to_disk`.
  void expect(const std::string &path, bool to_disk);
  //: Done with: let go.
  void drop(const std::string &path);
  //: Every file held that is not on disk, written there; their paths.
  std::vector<std::string> save();
};

//: Whether `path` was written, but is held in memory and is not on disk.
bool in_memory_only(const std::string &path);

//: Whether files are written with no filters at all: numbers are bitshuffle-
//: LZ4 (HDF5 filter 32008) otherwise, which a reader must have -- h5py with
//: hdf5plugin, DIALS's HDF5. mxi_convert --no-compress, for one that has not.
void set_uncompressed(bool on);

} // namespace rflx
} // namespace mxi

#endif // MXI_RFLX_HH
