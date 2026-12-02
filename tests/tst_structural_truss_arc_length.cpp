#include <QtTest>
#include <QCryptographicHash>
#include <QDataStream>
#include <QSaveFile>

#include <rbl_error.h>
#include <rml_model.h>

#include "rstructural_truss_arc_length.h"
#include "stage9_test_models.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

namespace
{
using Run = RStructuralTrussArcLength;
constexpr double rise = .15;
constexpr double referenceLoad = 337.5;
constexpr double leftEA = 100000.;

Run::Options options()
{
    Run::Options value;
    value.displacementScaleM = rise;
    return value;
}

RModel fixture(double rightEA = leftEA, double load = -referenceLoad)
{
    RModel model;
    model.addNode(RNode(-1.,0.,0.));
    model.addNode(RNode(1.,0.,0.));
    model.addNode(RNode(0.,rise,0.));
    for (uint bar=0;bar<2;++bar)
    {
        RElement element(R_ELEMENT_TRUSS1);
        element.setNodeId(0,bar);
        element.setNodeId(1,2);
        model.addElement(element,true,bar);
        RMaterial material(RMaterial::Solid);
        RMaterialProperty modulus(RMaterialProperty::ModulusOfElasiticity);
        modulus.add(293.15,bar == 0 ? leftEA : rightEA);
        material.add(modulus);
        model.getLine(bar).setCrossArea(1.);
        model.getLine(bar).setMaterial(material);
    }
    for (uint node=0;node<3;++node)
    {
        Stage9TestModels::addPoint(model,node,node);
        model.getPoint(node).addBoundaryCondition(Stage9TestModels::displacement(
            {{node != 2,node != 2,true}},{{0.,0.,0.}}));
    }
    RBoundaryCondition force(R_BOUNDARY_CONDITION_FORCE);
    Stage9TestModels::setComponent(force,R_VARIABLE_FORCE_X,false);
    Stage9TestModels::setComponent(force,R_VARIABLE_FORCE_Y,true,load);
    Stage9TestModels::setComponent(force,R_VARIABLE_FORCE_Z,false);
    model.getPoint(2).addBoundaryCondition(force);
    Stage9TestModels::setZeroGravity(model);
    model.setProblemTaskTree(RProblemTaskItem(R_PROBLEM_STRESS));
    return model;
}

double down(const Run::Point &point) { return -rise*point.coordinates.at(1); }
double load(const Run::Point &point) { return referenceLoad*point.coordinates.back(); }

// Independent engineering-strain bar law; deliberately does not use native assembly.
std::array<double,2> barForces(const Run::Point &point,double rightEA)
{
    const double x = rise*point.coordinates.at(0);
    const double y = rise+rise*point.coordinates.at(1);
    const double initialLength = std::hypot(1.,rise);
    return {{leftEA*(std::hypot(x+1.,y)-initialLength)/initialLength,
             rightEA*(std::hypot(x-1.,y)-initialLength)/initialLength}};
}

double independentResidual(const Run::Point &point,double rightEA)
{
    const auto forces = barForces(point,rightEA);
    const double x = rise*point.coordinates.at(0);
    const double y = rise+rise*point.coordinates.at(1);
    double fx = 0., fy = load(point);
    for (uint bar=0;bar<2;++bar)
    {
        const double dx = x+(bar == 0 ? 1. : -1.);
        const double length = std::hypot(dx,y);
        fx += forces[bar]*dx/length;
        fy += forces[bar]*y/length;
    }
    return std::hypot(fx,fy);
}

struct Trace
{
    std::vector<Run::Point> points;
    std::vector<QByteArray> checkpoints;
};

Trace trace(const RModel &model,double increment)
{
    Run run(model,options());
    Trace result;
    for (unsigned step=0;step<1200;++step)
    {
        result.points.push_back(run.accepted());
        result.checkpoints.push_back(run.checkpoint());
        if (down(run.accepted()) >= 2.*rise) return result;
        run.commit(run.prepare(increment));
    }
    throw std::runtime_error("Continuation did not reach the terminal displacement");
}

std::vector<std::array<double,2>> folds(const Trace &trace)
{
    std::vector<std::array<double,2>> result;
    for (std::size_t i=1;i<trace.points.size();++i)
    {
        const auto &a = trace.points[i-1];
        const auto &b = trace.points[i];
        if (a.tangent.back()*b.tangent.back() >= 0.) continue;
        const double weight = a.tangent.back()/(a.tangent.back()-b.tangent.back());
        result.push_back({{down(a)+weight*(down(b)-down(a)),
                           load(a)+weight*(load(b)-load(a))}});
    }
    return result;
}

double sampledPeak(const Trace &trace)
{
    double peak = 0.;
    for (const auto &point : trace.points) peak = std::max(peak,load(point));
    return peak;
}
}

class TestStructuralTrussArcLength : public QObject
{
    Q_OBJECT
private slots:
    void benchmark_data();
    void benchmark();
    void failureAndReplay_data();
    void failureAndReplay();
    void fourFreeDofAxialChain();
    void rejectedInputsAreAtomic();
    void committedResultReadback();
};

void TestStructuralTrussArcLength::benchmark_data()
{
    QTest::addColumn<double>("rightEA");
    QTest::newRow("symmetric") << leftEA;
    QTest::newRow("unequal") << 65000.;
}

void TestStructuralTrussArcLength::benchmark()
{
    QFETCH(double,rightEA);
    const auto model = fixture(rightEA);
    const auto coarse = trace(model,.04);
    const auto fine = trace(model,.02);
    const bool symmetric = rightEA == leftEA;
    const std::size_t expectedRows[] = {symmetric ? 66U : 61U,symmetric ? 131U : 121U};
    std::size_t level = 0;
    for (const Trace *history : {&coarse,&fine})
    {
        QCOMPARE(history->points.size(),expectedRows[level]);
        const auto turning = folds(*history);
        QCOMPARE(turning.size(),std::size_t(2));
        QVERIFY(turning[0][1] > 0.);
        QVERIFY(turning[1][1] < 0.);
        QVERIFY(std::abs(turning[0][0]-.063718816) < .001*.063718816);
        QVERIFY(std::abs(turning[1][0]-.236281184) < .001*.236281184);
        const double expectedPeak = symmetric ? 127.041797 : 100.0934133;
        // The unequal coarse sampled maximum is deliberately farther from the fold.
        if (symmetric || history == &fine)
            QVERIFY(std::abs(turning[0][1]-expectedPeak) < .001*expectedPeak);
        double maxIndependentResidual = 0.0;
        for (std::size_t i=0;i<history->points.size();++i)
        {
            const auto &point = history->points[i];
            QCOMPARE(point.sequence,std::uint64_t(i));
            QCOMPARE(point.coordinates.size(),std::size_t(3));
            QCOMPARE(point.tangent.size(),std::size_t(3));
            maxIndependentResidual = std::max(maxIndependentResidual, independentResidual(point,rightEA));
            QVERIFY(point.equilibriumResidualN < 2e-7);
            QVERIFY(point.tangent[1] < 0.);
            if (symmetric) QVERIFY(std::abs(point.coordinates[0]) < 1e-12);
        }
        QVERIFY(maxIndependentResidual < 2e-7);
        qInfo().noquote() << QStringLiteral("arc %1 points=%2 fold1_m=%3 fold2_m=%4 peak_N=%5 independent_residual_N=%6")
            .arg(level++ == 0 ? "coarse" : "fine").arg(history->points.size())
            .arg(turning[0][0],0,'g',16).arg(turning[1][0],0,'g',16)
            .arg(sampledPeak(*history),0,'g',16).arg(maxIndependentResidual,0,'g',16);
    }
    const auto coarseFolds = folds(coarse);
    const auto fineFolds = folds(fine);
    QVERIFY(std::abs(fineFolds[0][0]-.063718816) < std::abs(coarseFolds[0][0]-.063718816));
    const double peakReference = symmetric ? 127.041797 : 100.0934133;
    QVERIFY(std::abs(sampledPeak(fine)-peakReference) < std::abs(sampledPeak(coarse)-peakReference));
}

void TestStructuralTrussArcLength::failureAndReplay_data()
{
    QTest::addColumn<double>("rightEA");
    QTest::addColumn<unsigned>("beforeFold");
    QTest::newRow("symmetric") << leftEA << 29U;
    QTest::newRow("unequal") << 65000. << 27U;
}

void TestStructuralTrussArcLength::failureAndReplay()
{
    QFETCH(double,rightEA);
    QFETCH(unsigned,beforeFold);
    const auto model = fixture(rightEA);
    const auto uninterrupted = trace(model,.02);
    Run run(model,options());
    for (unsigned i=0;i<beforeFold;++i) run.commit(run.prepare(.02));
    const auto retained = run.accepted();
    const QByteArray saved = run.checkpoint();
    QCOMPARE(saved,uninterrupted.checkpoints.at(beforeFold));
    QVERIFY_EXCEPTION_THROWN(run.prepare(.02,1),std::runtime_error);
    QCOMPARE(run.checkpoint(),saved);
    QCOMPARE(run.accepted().sequence,retained.sequence);
    QCOMPARE(run.accepted().coordinates,retained.coordinates);
    QCOMPARE(run.accepted().tangent,retained.tangent);
    QCOMPARE(run.accepted().lastIncrement,retained.lastIncrement);

    QTemporaryDir directory;
    QVERIFY(directory.isValid());
    const QString checkpointPath = directory.filePath("accepted.arc");
    QSaveFile output(checkpointPath);
    QVERIFY(output.open(QIODevice::WriteOnly));
    QCOMPARE(output.write(saved),saved.size());
    QVERIFY(output.commit());
    QFile input(checkpointPath);
    QVERIFY(input.open(QIODevice::ReadOnly));
    Run resumed(model,options());
    resumed.restore(input.readAll());
    QCOMPARE(resumed.checkpoint(),saved);
    Run resumedAfterFold(model,options());
    resumedAfterFold.restore(uninterrupted.checkpoints.at(beforeFold + 1));
    for (std::size_t i=beforeFold+1;i<uninterrupted.points.size();++i)
    {
        run.commit(run.prepare(.02));
        resumed.commit(resumed.prepare(.02));
        QCOMPARE(run.checkpoint(),uninterrupted.checkpoints[i]);
        QCOMPARE(resumed.checkpoint(),uninterrupted.checkpoints[i]);
        if (i > beforeFold + 1) resumedAfterFold.commit(resumedAfterFold.prepare(.02));
        QCOMPARE(resumedAfterFold.checkpoint(),uninterrupted.checkpoints[i]);
    }
    QVERIFY(down(resumed.accepted()) >= 2.*rise);
    qInfo() << "Checkpoint replay matched all accepted states after sequence" << beforeFold
            << "through" << resumed.accepted().sequence;
}

void TestStructuralTrussArcLength::rejectedInputsAreAtomic()
{
    const auto model = fixture();
    Run run(model,options());
    Run other(model,options());
    const auto initial = run.checkpoint();
    const auto trial = run.prepare(.02);
    QVERIFY_EXCEPTION_THROWN(other.commit(trial),std::invalid_argument);
    QCOMPARE(other.checkpoint(),initial);
    run.commit(trial);
    const auto accepted = run.checkpoint();
    QVERIFY_EXCEPTION_THROWN(run.commit(trial),std::invalid_argument);
    QCOMPARE(run.checkpoint(),accepted);
    const auto stale = run.prepare(.02);
    run.restore(accepted);
    QVERIFY_EXCEPTION_THROWN(run.commit(stale),std::invalid_argument);
    QCOMPARE(run.checkpoint(),accepted);

    QByteArray corrupt = accepted;
    corrupt[corrupt.size()/2] = char(corrupt.at(corrupt.size()/2)^1);
    const auto replacePayloadVector = [](const QByteArray &bytes, std::size_t vectorIndex, const std::vector<double> &values) {
        QByteArray contents = bytes.left(bytes.size() - 32);
        QDataStream payload(&contents,QIODevice::ReadWrite);
        payload.setVersion(QDataStream::Qt_6_0);
        // Skip the fixed header, source signature, sequence and earlier vectors.
        const auto offset = 3 * sizeof(quint32) + 32 + sizeof(quint64) + vectorIndex * values.size() * sizeof(double);
        if (!payload.device()->seek(offset)) throw std::runtime_error("Could not construct a checkpoint corruption case");
        for (double value : values) payload << value;
        if (payload.status() != QDataStream::Ok) throw std::runtime_error("Could not write a checkpoint corruption case");
        return contents + QCryptographicHash::hash(contents,QCryptographicHash::Sha256);
    };
    auto displaced = run.accepted().coordinates;
    displaced[0] += .02;
    const auto unbalanced = replacePayloadVector(accepted,0,displaced);
    auto reversedTangent = run.accepted().tangent;
    for (double &value : reversedTangent) value = -value;
    const auto reversed = replacePayloadVector(accepted,1,reversedTangent);
    const auto repeated = replacePayloadVector(accepted,0,run.accepted().previousCoordinates);
    for (const auto &bad : {QByteArray(),accepted.left(accepted.size()-1),accepted+QByteArray("x"),
                            corrupt,unbalanced,reversed,repeated})
    {
        QVERIFY_EXCEPTION_THROWN(run.restore(bad),std::invalid_argument);
        QCOMPARE(run.checkpoint(),accepted);
    }
    Run tinyStep(model,options());
    tinyStep.commit(tinyStep.prepare(1e-14));
    const auto tinyAccepted = tinyStep.checkpoint();
    tinyStep.restore(tinyAccepted);
    const auto stationaryTinyStep = replacePayloadVector(tinyAccepted,0,tinyStep.accepted().previousCoordinates);
    QVERIFY_EXCEPTION_THROWN(tinyStep.restore(stationaryTinyStep),std::invalid_argument);
    QCOMPARE(tinyStep.checkpoint(),tinyAccepted);
    for (double increment : {0.,-.02,std::numeric_limits<double>::quiet_NaN(),
                             std::numeric_limits<double>::infinity()})
    {
        QVERIFY_EXCEPTION_THROWN(run.prepare(increment),std::invalid_argument);
        QCOMPARE(run.checkpoint(),accepted);
    }
    for (const auto &wrongModel : {fixture(65000.),fixture(leftEA,-300.)})
    {
        Run wrong(wrongModel,options());
        const auto before = wrong.checkpoint();
        QVERIFY_EXCEPTION_THROWN(wrong.restore(accepted),std::invalid_argument);
        QCOMPARE(wrong.checkpoint(),before);
        QVERIFY_EXCEPTION_THROWN(run.resultModel(wrongModel),std::invalid_argument);
    }
    auto wrongOptions = options();
    wrongOptions.displacementScaleM = .3;
    Run wrongScale(model,wrongOptions);
    const auto before = wrongScale.checkpoint();
    QVERIFY_EXCEPTION_THROWN(wrongScale.restore(accepted),std::invalid_argument);
    QCOMPARE(wrongScale.checkpoint(),before);
    auto wrongFamily = model;
    wrongFamily.setProblemTaskTree(RProblemTaskItem(R_PROBLEM_HEAT));
    QVERIFY_EXCEPTION_THROWN(Run(wrongFamily,options()),RError);
}

void TestStructuralTrussArcLength::fourFreeDofAxialChain()
{
    constexpr uint memberCount = 4;
    constexpr double force = 200.0;
    RModel model;
    for (uint i = 0; i <= memberCount; ++i)
        model.addNode(RNode(double(i),0.,0.));
    for (uint i = 0; i < memberCount; ++i)
    {
        RElement element(R_ELEMENT_TRUSS1);
        element.setNodeId(0,i);
        element.setNodeId(1,i + 1);
        model.addElement(element,true,0);
    }
    Stage9TestModels::assignMaterial(model.getLine(0));
    for (uint node = 0; node <= memberCount; ++node)
    {
        Stage9TestModels::addPoint(model,node,node);
        model.getPoint(node).addBoundaryCondition(Stage9TestModels::displacement(
            {{node == 0,true,true}},{{0.,0.,0.}}));
    }
    RBoundaryCondition loadAtEnd(R_BOUNDARY_CONDITION_FORCE);
    Stage9TestModels::setComponent(loadAtEnd,R_VARIABLE_FORCE_X,true,force);
    Stage9TestModels::setComponent(loadAtEnd,R_VARIABLE_FORCE_Y,false);
    Stage9TestModels::setComponent(loadAtEnd,R_VARIABLE_FORCE_Z,false);
    model.getPoint(memberCount).addBoundaryCondition(loadAtEnd);
    Stage9TestModels::setZeroGravity(model);
    model.setProblemTaskTree(RProblemTaskItem(R_PROBLEM_STRESS));

    Run run(model,options());
    QCOMPARE(run.freeDofs(),(std::vector<std::size_t>{3,6,9,12}));
    for (unsigned step = 0; step < 9; ++step)
        run.commit(run.prepare(.05));
    const double multiplier = run.accepted().coordinates.back();
    QVERIFY(multiplier > 0.0);
    const auto q = run.displacements();
    const double elongationPerMember = force * multiplier
        / (Stage9TestModels::YoungModulus * Stage9TestModels::Area);
    for (uint node = 0; node <= memberCount; ++node)
    {
        QVERIFY(std::abs(q[3*node] - node * elongationPerMember) < 1e-12);
        QCOMPARE(q[3*node + 1],0.0);
        QCOMPARE(q[3*node + 2],0.0);
    }
}

void TestStructuralTrussArcLength::committedResultReadback()
{
    auto source = fixture(65000.);
    for (auto type : {R_VARIABLE_VELOCITY,R_VARIABLE_ACCELERATION})
    {
        auto &field = source.getVariable(source.addVariable(RVariable(type)));
        field.setApplyType(R_VARIABLE_APPLY_NODE);
        field.resize(3,source.getNNodes());
        field.setValue(0,2,1.0);
    }
    Run run(source,options());
    QCOMPARE(run.freeDofs(),(std::vector<std::size_t>{6,7}));
    for (unsigned i=0;i<28;++i) run.commit(run.prepare(.02));
    const auto retained = run.checkpoint();
    const auto trial = run.prepare(.02);
    Q_UNUSED(trial);
    const RModel result = run.resultModel(source);
    QCOMPARE(run.checkpoint(),retained);
    QCOMPARE(source.findVariable(R_VARIABLE_DISPLACEMENT),RConstants::eod);
    QTemporaryDir directory;
    QVERIFY(directory.isValid());
    RModel reopened;
    reopened.read(result.write(directory.filePath("accepted.rbm"),false));
    for (auto type : {R_VARIABLE_VELOCITY,R_VARIABLE_ACCELERATION})
    {
        const auto sourceField = source.findVariable(type);
        QVERIFY(sourceField != RConstants::eod);
        QCOMPARE(source.getVariable(sourceField).getValue(0,2),1.0);
        QCOMPARE(reopened.findVariable(type),RConstants::eod);
    }
    const uint qPosition = reopened.findVariable(R_VARIABLE_DISPLACEMENT);
    const uint stressPosition = reopened.findVariable(R_VARIABLE_STRESS_NORMAL);
    QVERIFY(qPosition != RConstants::eod);
    QVERIFY(stressPosition != RConstants::eod);
    const auto q = run.displacements();
    QCOMPARE(q.size(),std::size_t(9));
    for (uint node=0;node<3;++node)
        for (uint axis=0;axis<3;++axis)
            QCOMPARE(reopened.getVariable(qPosition).getValue(axis,node),q[3*node+axis]);
    const auto axial = barForces(run.accepted(),65000.);
    for (uint bar=0;bar<2;++bar)
        QVERIFY(std::abs(reopened.getVariable(stressPosition).getValue(0,bar)-axial[bar]) < 1e-8);
}

QTEST_APPLESS_MAIN(TestStructuralTrussArcLength)
#include "tst_structural_truss_arc_length.moc"
