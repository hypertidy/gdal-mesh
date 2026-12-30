// gdal driver mesh export: the triangles of a mesh as one geoarrow.triangles
// column, in an Arrow or Parquet file. The type is a draft:
// https://mdsumner.github.io/trianglewins/dev-drafts/geoarrow-triangles-proposal/
#include "meshio.hpp"

#include <arrow/api.h>
#include <arrow/io/interfaces.h>
#include <arrow/ipc/writer.h>
#include <arrow/util/compression.h>
#include <parquet/arrow/writer.h>

namespace gdalmesh
{

namespace
{

constexpr int64_t BATCH_ROWS = 1 << 16;

// Lets Arrow write to any GDAL path.
class VSIOutputStream final : public arrow::io::OutputStream
{
  public:
    explicit VSIOutputStream(VSILFILE *fp) : m_fp(fp)
    {
    }

    ~VSIOutputStream() override
    {
        if (m_fp)
            VSIFCloseL(m_fp);
    }

    arrow::Status Close() override
    {
        VSILFILE *fp = m_fp;
        m_fp = nullptr;
        if (fp && VSIFCloseL(fp) != 0)
            return arrow::Status::IOError("cannot close the file");
        return arrow::Status::OK();
    }

    bool closed() const override
    {
        return !m_fp;
    }

    arrow::Result<int64_t> Tell() const override
    {
        return m_pos;
    }

    arrow::Status Write(const void *data, int64_t n) override
    {
        const auto size = static_cast<size_t>(n);
        if (n > 0 && (!m_fp || VSIFWriteL(data, 1, size, m_fp) != size))
            return arrow::Status::IOError("cannot write to the file");
        m_pos += n;
        return arrow::Status::OK();
    }

    using arrow::io::OutputStream::Write;

  private:
    VSILFILE *m_fp;
    int64_t m_pos = 0;
};

// What is exported, with vertices numbered by first appearance in triangles.
struct Export
{
    std::vector<const char *> dims;
    std::vector<std::vector<double>> coords;  // one vector per dimension
    std::vector<int32_t> index;               // 3 per triangle
    std::vector<int32_t> set_id;              // -1 where nothing covers
    std::vector<int32_t> set_offset;          // rows of set_feature, by set
    std::vector<int32_t> set_feature;
    std::vector<uint8_t> constrained;  // 3 per triangle
    int64_t missing = 0;               // vertices with no z or no m
    int64_t repeated = 0;              // vertices at the place of another
};

template <class Builder, class T>
arrow::Result<std::shared_ptr<arrow::Array>> ToArray(const std::vector<T> &v)
{
    Builder builder;
    ARROW_RETURN_NOT_OK(builder.AppendValues(v));
    return builder.Finish();
}

arrow::Result<std::shared_ptr<arrow::Table>>
MakeTable(const Export &e, bool decoded, const std::string &osMetadata)
{
    using arrow::field;
    const auto rows = static_cast<int64_t>(e.set_id.size());
    arrow::FieldVector dims;
    arrow::ArrayVector columns;
    for (size_t d = 0; d < e.dims.size(); ++d)
    {
        dims.push_back(field(e.dims[d], arrow::float64(), false));
        std::vector<double> flat;
        if (decoded)
            for (int32_t i : e.index)
                flat.push_back(e.coords[d][static_cast<size_t>(i)]);
        ARROW_ASSIGN_OR_RAISE(auto column,
                              ToArray<arrow::DoubleBuilder>(
                                  decoded ? flat : e.coords[d]));
        columns.push_back(column);
    }
    const auto coordinate = arrow::struct_(dims);
    std::shared_ptr<arrow::Array> vertices = std::make_shared<arrow::StructArray>(
        coordinate, columns[0]->length(), columns);
    if (!decoded)
    {
        ARROW_ASSIGN_OR_RAISE(auto index, ToArray<arrow::Int32Builder>(e.index));
        ARROW_ASSIGN_OR_RAISE(
            vertices, arrow::DictionaryArray::FromArrays(
                          arrow::dictionary(arrow::int32(), coordinate), index,
                          vertices));
    }
    const auto triangleType = arrow::fixed_size_list(
        field("vertices", vertices->type(), false), 3);
    const auto triangles = std::make_shared<arrow::FixedSizeListArray>(
        triangleType, rows, vertices);

    // Which features cover each triangle, written out, so that the file
    // needs no other.
    arrow::Int32Builder sets;
    std::vector<int32_t> offsets{0}, features;
    for (int32_t s : e.set_id)
    {
        if (s < 0)
            ARROW_RETURN_NOT_OK(sets.AppendNull());
        else
        {
            ARROW_RETURN_NOT_OK(sets.Append(s));
            const auto i = static_cast<size_t>(s);
            features.insert(features.end(),
                            e.set_feature.begin() + e.set_offset[i],
                            e.set_feature.begin() + e.set_offset[i + 1]);
            if (features.size() >
                static_cast<size_t>(std::numeric_limits<int32_t>::max()))
                return arrow::Status::CapacityError(
                    "more than 2^31 - 1 rows of covering features");
        }
        offsets.push_back(static_cast<int32_t>(features.size()));
    }
    ARROW_ASSIGN_OR_RAISE(auto setArray, sets.Finish());
    ARROW_ASSIGN_OR_RAISE(auto offsetArray, ToArray<arrow::Int32Builder>(offsets));
    ARROW_ASSIGN_OR_RAISE(auto featureArray,
                          ToArray<arrow::Int32Builder>(features));
    const auto featuresType = arrow::list(field("item", arrow::int32(), false));
    const auto featureLists = std::make_shared<arrow::ListArray>(
        featuresType, rows,
        std::static_pointer_cast<arrow::Int32Array>(offsetArray)->values(),
        featureArray);

    arrow::BooleanBuilder flags;
    ARROW_RETURN_NOT_OK(flags.AppendValues(
        e.constrained.data(), static_cast<int64_t>(e.constrained.size())));
    ARROW_ASSIGN_OR_RAISE(auto flagArray, flags.Finish());
    const auto constrainedType =
        arrow::fixed_size_list(field("item", arrow::boolean(), false), 3);
    const auto constrained = std::make_shared<arrow::FixedSizeListArray>(
        constrainedType, rows, flagArray);

    const auto extension = arrow::key_value_metadata(
        {"ARROW:extension:name", "ARROW:extension:metadata"},
        {"geoarrow.triangles", osMetadata});
    const auto schema = arrow::schema(
        {field("triangles", triangleType, false, extension),
         field("set_id", arrow::int32()), field("features", featuresType, false),
         field("constrained", constrainedType, false)});
    auto table = arrow::Table::Make(
        schema, {triangles, setArray, featureLists, constrained}, rows);
    ARROW_RETURN_NOT_OK(table->Validate());
    return table;
}

enum class Kind
{
    File,
    Stream,
    Parquet
};

arrow::Status Write(const arrow::Table &table, Kind kind,
                    const std::shared_ptr<arrow::io::OutputStream> &out)
{
    if (kind == Kind::Parquet)
    {
        parquet::WriterProperties::Builder properties;
        if (arrow::util::Codec::IsAvailable(arrow::Compression::SNAPPY))
            properties.compression(arrow::Compression::SNAPPY);
        // The Arrow schema in the file keeps the extension name.
        const auto arrowProperties =
            parquet::ArrowWriterProperties::Builder().store_schema()->build();
        ARROW_RETURN_NOT_OK(parquet::arrow::WriteTable(
            table, arrow::default_memory_pool(), out, 1 << 20,
            properties.build(), arrowProperties));
        return out->Close();
    }
    ARROW_ASSIGN_OR_RAISE(auto writer,
                          kind == Kind::Stream
                              ? arrow::ipc::MakeStreamWriter(out, table.schema())
                              : arrow::ipc::MakeFileWriter(out, table.schema()));
    // An empty table has no batch, and then the dictionary's type is all that
    // a reader gets.
    ARROW_RETURN_NOT_OK(writer->WriteTable(table, BATCH_ROWS));
    ARROW_RETURN_NOT_OK(writer->Close());
    return out->Close();
}

class MeshExportAlgorithm final : public GDALAlgorithm
{
  public:
    MeshExportAlgorithm()
        : GDALAlgorithm("export",
                        "Write the triangles of a mesh as a geoarrow.triangles "
                        "column (draft type)",
                        "https://github.com/hypertidy/gdal-mesh")
    {
        AddArg("input", 'i', "Input mesh directory", &m_input)
            .SetPositional()
            .SetRequired();
        AddArg("output", 'o',
               "Output file: .arrow (Arrow file), .arrows (Arrow stream) or "
               ".parquet",
               &m_output)
            .SetPositional()
            .SetRequired();
        AddArg("overwrite", 0, "Replace an existing file", &m_overwrite);
    }

  protected:
    bool RunImpl(GDALProgressFunc, void *) override;

  private:
    bool Load(const MeshDir &dir, Export &e);
    bool Metadata(const MeshDir &dir, std::string &osJSON);

    std::string m_input{};
    std::string m_output{};
    bool m_overwrite = false;
};

bool MeshExportAlgorithm::Load(const MeshDir &dir, Export &e)
{
    std::vector<std::vector<int64_t>> t, c, sf;
    std::vector<std::vector<double>> v;
    e.dims = {"x", "y"};
    {
        auto poDS = dir.OpenTable("vertices");
        if (!poDS)
            return false;
        for (const char *pszName : {"z", "m"})
            if (poDS->GetLayer(0)->GetLayerDefn()->GetFieldIndex(pszName) >= 0)
                e.dims.push_back(pszName);
    }
    if (!ReadColumns(dir, "vertices", e.dims, v) ||
        !ReadColumns(dir, "triangles", {"v0", "v1", "v2", "set_id"}, t) ||
        !ReadColumns(dir, "constraints", {"v0", "v1"}, c) ||
        !ReadColumns(dir, "set_features", {"set_id", "feature"}, sf))
        return false;

    auto broken = [this](const char *pszWhat)
    {
        ReportError(CE_Failure, CPLE_AppDefined,
                    "%s: %s. Try: gdal driver mesh info --check",
                    m_input.c_str(), pszWhat);
        return false;
    };
    int64_t nSets = 0;
    for (int64_t s : t[3])
        nSets = std::max(nSets, s + 1);
    // The table is in set order, so its rows for one set are together.
    e.set_offset.assign(1, 0);
    for (size_t i = 0; i < sf[0].size(); ++i)
    {
        const auto set = static_cast<int64_t>(e.set_offset.size()) - 1;
        if (sf[0][i] == set + 1 && i > 0)
            e.set_offset.push_back(static_cast<int32_t>(i));
        else if (sf[0][i] != set)
            return broken("set_features is not in set order");
        e.set_feature.push_back(static_cast<int32_t>(sf[1][i]));
    }
    if (!sf[0].empty())
        e.set_offset.push_back(static_cast<int32_t>(sf[0].size()));
    if (nSets != static_cast<int64_t>(e.set_offset.size()) - 1)
        return broken("triangles and set_features have different sets");

    PairIndex constraints, places;
    bool isNew = false;
    for (size_t i = 0; i < c[0].size(); ++i)
        constraints.Add(static_cast<uint64_t>(c[0][i]),
                        static_cast<uint64_t>(c[1][i]), isNew);

    std::vector<int32_t> number(v[0].size(), -1);
    e.coords.resize(e.dims.size());
    for (size_t i = 0; i < t[0].size(); ++i)
    {
        for (size_t k = 0; k < 3; ++k)
        {
            const int64_t a = t[k][i], b = t[(k + 1) % 3][i];
            if (a < 0 || a >= static_cast<int64_t>(v[0].size()))
                return broken("a triangle refers to a missing vertex");
            const auto from = static_cast<size_t>(a);
            if (number[from] < 0)
            {
                number[from] = static_cast<int32_t>(e.coords[0].size());
                bool bMissing = false;
                for (size_t d = 0; d < e.dims.size(); ++d)
                {
                    e.coords[d].push_back(v[d][from]);
                    bMissing |= std::isnan(v[d][from]);
                }
                e.missing += bMissing;
                places.Add(DoubleBits(v[0][from]), DoubleBits(v[1][from]), isNew);
                e.repeated += !isNew;
            }
            e.index.push_back(number[from]);
            e.constrained.push_back(
                constraints.Find(static_cast<uint64_t>(std::min(a, b)),
                                 static_cast<uint64_t>(std::max(a, b))) >= 0);
        }
        e.set_id.push_back(static_cast<int32_t>(t[3][i]));
    }
    return true;
}

// The GeoArrow extension metadata: the CRS as PROJJSON, and how vertices were
// matched.
bool MeshExportAlgorithm::Metadata(const MeshDir &dir, std::string &osJSON)
{
    CPLJSONDocument oDoc;
    auto oRoot = oDoc.GetRoot();
    const std::string osCRS = dir.manifest.GetString("crs");
    if (!osCRS.empty())
    {
        OGRSpatialReference oSRS;
        char *pszJSON = nullptr;
        CPLJSONDocument oCRS;
        const bool ok = oSRS.importFromWkt(osCRS.c_str()) == OGRERR_NONE &&
                        oSRS.exportToPROJJSON(&pszJSON, nullptr) == OGRERR_NONE &&
                        oCRS.LoadMemory(std::string(pszJSON));
        CPLFree(pszJSON);
        if (!ok)
        {
            ReportError(CE_Failure, CPLE_AppDefined,
                        "Cannot write the CRS as PROJJSON");
            return false;
        }
        oRoot.Add("crs", oCRS.GetRoot());
        oRoot.Add("crs_type", "projjson");
    }
    oRoot.Add("vertex_identity", dir.manifest.GetString("vertex_identity"));
    osJSON = oRoot.Format(CPLJSONObject::PrettyFormat::Plain);
    return true;
}

bool MeshExportAlgorithm::RunImpl(GDALProgressFunc, void *)
{
    const std::string osExt = CPLGetExtensionSafe(m_output.c_str());
    const bool bParquet = EQUAL(osExt.c_str(), "parquet");
    const bool bStream = EQUAL(osExt.c_str(), "arrows");
    if (!bParquet && !bStream && !EQUAL(osExt.c_str(), "arrow"))
    {
        ReportError(CE_Failure, CPLE_IllegalArg,
                    "The output must end in .arrow, .arrows or .parquet");
        return false;
    }
    VSIStatBufL sStat;
    if (VSIStatL(m_output.c_str(), &sStat) == 0 &&
        (!m_overwrite || VSI_ISDIR(sStat.st_mode)))
    {
        ReportError(CE_Failure, CPLE_AppDefined, "%s exists%s", m_output.c_str(),
                    VSI_ISDIR(sStat.st_mode) ? " and is a directory"
                                             : ": use --overwrite to replace it");
        return false;
    }

    MeshDir dir;
    if (!dir.Open(m_input))
        return false;
    if (dir.manifest.GetString("form") != "triangles")
    {
        ReportError(CE_Failure, CPLE_NotSupported,
                    "%s has no triangles: make it with create --triangulate",
                    m_input.c_str());
        return false;
    }
    Export e;
    std::string osMetadata;
    if (!Load(dir, e) || !Metadata(dir, osMetadata))
        return false;
    if (e.missing)
        ReportError(CE_Warning, CPLE_AppDefined,
                    CPL_FRMT_GIB " vertices, such as crossings, lack a z or m: "
                                 "it is written as NaN",
                    static_cast<GIntBig>(e.missing));
    if (e.repeated)
        ReportError(CE_Warning, CPLE_AppDefined,
                    CPL_FRMT_GIB " vertices have the same x and y as another%s",
                    static_cast<GIntBig>(e.repeated),
                    bParquet ? ": a reader of the Parquet file will merge them"
                             : "");

    auto table = MakeTable(e, bParquet, osMetadata);
    arrow::Status status = table.status();
    if (status.ok())
    {
        VSILFILE *fp = VSIFOpenL(m_output.c_str(), "wb");
        if (!fp)
        {
            ReportError(CE_Failure, CPLE_OpenFailed, "Cannot create %s",
                        m_output.c_str());
            return false;
        }
        const auto out = std::make_shared<VSIOutputStream>(fp);
        status = Write(**table,
                       bParquet  ? Kind::Parquet
                       : bStream ? Kind::Stream
                                 : Kind::File,
                       out);
        if (!status.ok())
        {
            (void)out->Close();
            if (VSIUnlink(m_output.c_str()) != 0)
                ReportError(CE_Warning, CPLE_FileIO, "Cannot remove %s",
                            m_output.c_str());
        }
    }
    if (!status.ok())
        ReportError(CE_Failure, CPLE_AppDefined, "Cannot write %s: %s",
                    m_output.c_str(), status.ToString().c_str());
    return status.ok();
}

}  // namespace

GDALAlgorithm *NewExportAlgorithm()
{
    return new MeshExportAlgorithm();
}

}  // namespace gdalmesh
