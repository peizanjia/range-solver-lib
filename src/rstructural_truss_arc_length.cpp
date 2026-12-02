#include "rstructural_truss_arc_length.h"

#include <QCryptographicHash>
#include <QDataStream>
#include <QIODevice>
#include <rml_model.h>
#include <rml_problem_setup.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <utility>

namespace
{
using Vector = std::vector<double>;
using Matrix = std::vector<Vector>;
constexpr std::size_t maxFreeDofs = 128;

bool finitePositive(double value)
{
    return std::isfinite(value) && value > 0.0;
}

double dot(const Vector &left, const Vector &right)
{
    return std::inner_product(left.begin(), left.end(), right.begin(), 0.0);
}

double projectedAdvance(const Vector &next, const Vector &previous, const Vector &direction)
{
    double advance = 0.0;
    for (std::size_t index = 0; index < next.size(); ++index)
        advance += (next[index] - previous[index]) * direction[index];
    return advance;
}

double norm(const Vector &values)
{
    double result = 0.0;
    for (double value : values)
        result = std::hypot(result, value);
    return result;
}

double rowScale(const Vector &row)
{
    double scale = 0.0;
    for (double value : row)
        scale = std::max(scale, std::abs(value));
    return scale;
}

Vector solveBordered(Matrix matrix, Vector rightHandSide)
{
    const auto size = matrix.size();
    Vector scales;
    for (const auto &row : matrix)
    {
        const double scale = rowScale(row);
        if (!finitePositive(scale))
            throw std::runtime_error("Singular or nonfinite TRUSS1 continuation system");
        scales.push_back(scale);
    }
    constexpr double pivotTolerance = 64 * std::numeric_limits<double>::epsilon();
    for (std::size_t column = 0; column < size; ++column)
    {
        auto pivot = column;
        for (std::size_t row = column + 1; row < size; ++row)
            if (std::abs(matrix[row][column]) / scales[row] > std::abs(matrix[pivot][column]) / scales[pivot])
                pivot = row;
        const double relativePivot = std::abs(matrix[pivot][column]) / scales[pivot];
        if (!std::isfinite(relativePivot) || relativePivot <= pivotTolerance)
            throw std::runtime_error("Singular or nonfinite TRUSS1 continuation system");
        std::swap(matrix[pivot], matrix[column]);
        std::swap(rightHandSide[pivot], rightHandSide[column]);
        std::swap(scales[pivot], scales[column]);
        for (std::size_t row = column + 1; row < size; ++row)
        {
            const double multiplier = matrix[row][column] / matrix[column][column];
            for (std::size_t i = column + 1; i < size; ++i)
                matrix[row][i] -= multiplier * matrix[column][i];
            rightHandSide[row] -= multiplier * rightHandSide[column];
        }
    }
    Vector solution(size, 0.0);
    for (std::size_t row = size; row-- > 0;)
    {
        for (std::size_t column = row + 1; column < size; ++column)
            rightHandSide[row] -= matrix[row][column] * solution[column];
        solution[row] = rightHandSide[row] / matrix[row][row];
    }
    if (!std::isfinite(norm(solution)))
        throw std::runtime_error("Nonfinite TRUSS1 continuation correction");
    return solution;
}

bool satisfiesTangent(const Matrix &jacobian, const Vector &tangent)
{
    for (std::size_t row = 0; row + 1 < jacobian.size(); ++row)
    {
        const auto &gradient = jacobian[row];
        const double residual = std::abs(dot(gradient, tangent)) / rowScale(gradient);
        if (!(residual <= 1e-9)) return false;
    }
    return true;
}

Vector orientedTangent(const Matrix &jacobian, const Vector &orientation)
{
    Vector direction(jacobian.size(), 0.0);
    direction.back() = 1.0;
    auto tangent = solveBordered(jacobian, std::move(direction));
    const double length = norm(tangent);
    if (!finitePositive(length))
        throw std::runtime_error("Nonfinite or zero TRUSS1 continuation tangent");
    for (double &component : tangent)
        component /= length;
    if (!(dot(tangent, orientation) > 0.0) || !satisfiesTangent(jacobian, tangent))
        throw std::runtime_error("TRUSS1 continuation tangent is inconsistent with its orientation or equilibrium");
    return tangent;
}

RStructuralStaticTrussModelData passiveModel(const RModel &source)
{
    const auto &setup = source.getProblemSetup();
    if (setup.getStructuralCableSetup().enabled || setup.getStructuralPiezoSetup().enabled
        || setup.getStructuralPiezoLayeredSetup().enabled || setup.getStructuralPiezoAxialSetup().enabled
        || setup.getStructuralThermalControlSetup().enabled
        || setup.getStructuralPiezoReadoutSetup().hasNonDefaultData()
        || setup.getStructuralNativeControlSpec().hasNonDefaultData() || setup.getStructuralNativeControlState().available
        || setup.getStructuralPiezoLayeredRestart().available || setup.getStructuralPiezoAxialRestart().available)
        throw std::invalid_argument("Arc-length continuation requires passive, isothermal TRUSS1 statics");
    auto data = RStructuralStaticTrussModel::build(source);
    if (std::any_of(data.prescribedDisplacements.begin(), data.prescribedDisplacements.end(),
                    [](double value) { return value != 0.0; }))
        throw std::invalid_argument("Arc-length continuation requires homogeneous supports");
    return data;
}

QByteArray modelSignature(const RModel &source, const RStructuralStaticTrussModelData &model,
                          const RStructuralTrussArcLength::Options &options)
{
    QByteArray data;
    QDataStream stream(&data, QIODevice::WriteOnly);
    stream.setVersion(QDataStream::Qt_6_0);
    stream.setByteOrder(QDataStream::BigEndian);
    stream.setFloatingPointPrecision(QDataStream::DoublePrecision);
    stream << quint32(1) << options.displacementScaleM << options.normalizedTolerance;
    stream << source.getNNodes() << source.getNElements();
    for (uint index = 0; index < source.getNNodes(); ++index)
    {
        const auto &xyz = model.nodes[index];
        stream << source.getNodePhysicalId(index) << xyz[0] << xyz[1] << xyz[2];
    }
    for (uint index = 0; index < source.getNElements(); ++index)
        stream << source.getElementPhysicalId(index);
    stream << quint64(model.members.size());
    for (const auto &member : model.members)
        stream << member.elementId << member.node1 << member.node2 << member.area
               << member.youngModulus << member.referenceLength;
    for (std::size_t index = 0; index < model.deadNodalLoads.size(); ++index)
        stream << bool(model.prescribedMask[index]) << model.deadNodalLoads[index];
    if (stream.status() != QDataStream::Ok)
        throw std::runtime_error("Could not encode the TRUSS1 continuation model identity");
    return QCryptographicHash::hash(data, QCryptographicHash::Sha256);
}
}

struct RStructuralTrussArcLength::Evaluation
{
    Vector residual;
    Matrix jacobian;
};

RStructuralTrussArcLength::RStructuralTrussArcLength(const RModel &source, Options options)
    : options(options), model(passiveModel(source))
{
    if (!finitePositive(options.displacementScaleM) || !finitePositive(options.normalizedTolerance)
        || options.normalizedTolerance >= 1.0)
        throw std::invalid_argument("Invalid TRUSS1 continuation scales or tolerance");

    for (std::size_t dof = 0; dof < model.prescribedMask.size(); ++dof)
    {
        if (model.prescribedMask[dof]) continue;
        free.push_back(dof);
        referenceForce = std::hypot(referenceForce, model.deadNodalLoads[dof]);
        if (free.size() > maxFreeDofs)
            throw std::invalid_argument("TRUSS1 continuation supports at most 128 free mechanical DOFs");
    }
    if (!finitePositive(referenceForce) || !finitePositive(options.normalizedTolerance * referenceForce))
        throw std::invalid_argument("TRUSS1 continuation requires a nonzero representable reference load on free DOFs");

    for (const auto &member : model.members)
        members.push_back({source.getElementPhysicalId(member.elementId), member.node1, member.node2,
                           RStructuralTrussPassiveLaw{member.referenceLength, member.area * member.youngModulus}});
    inputs.assign(members.size(), RStructuralTrussNoInput{});
    signature = modelSignature(source, model, options);

    current.coordinates.assign(free.size() + 1, 0.0);
    Vector increasingLoad(current.coordinates.size(), 0.0);
    increasingLoad.back() = 1.0;
    const auto initial = evaluate(current.coordinates, increasingLoad);
    const double residual = norm(initial.residual);
    if (!(residual <= options.normalizedTolerance))
        throw std::invalid_argument("The TRUSS1 reference geometry is not an unloaded equilibrium");
    current.equilibriumResidualN = residual * referenceForce;
    current.tangent = orientedTangent(initial.jacobian, increasingLoad);
    initialTangent = current.tangent;
    current.previousCoordinates = current.coordinates;
    current.previousTangent = current.tangent;
}

std::vector<double> RStructuralTrussArcLength::fullDisplacements(const Vector &coordinates) const
{
    Vector result(model.prescribedMask.size(), 0.0);
    for (std::size_t index = 0; index < free.size(); ++index)
        result[free[index]] = coordinates[index] * options.displacementScaleM;
    return result;
}

std::vector<double> RStructuralTrussArcLength::displacements() const
{
    return fullDisplacements(current.coordinates);
}

RStructuralTrussArcLength::Evaluation RStructuralTrussArcLength::evaluate(
    const Vector &coordinates, const Vector &border) const
{
    const auto assembled = RStructuralTrussAssembly::evaluate(model.nodes, fullDisplacements(coordinates), members, inputs);
    const auto dimension = coordinates.size();
    Evaluation result{Vector(dimension, 0.0), Matrix(dimension, Vector(dimension, 0.0))};
    result.jacobian.back() = border;
    for (std::size_t row = 0; row < free.size(); ++row)
    {
        const auto dof = uint(free[row]);
        const double scaledLoad = model.deadNodalLoads[dof] / referenceForce;
        result.residual[row] = assembled.internalForces[dof] / referenceForce - coordinates.back() * scaledLoad;
        result.jacobian[row].back() = -scaledLoad;
        for (std::size_t column = 0; column < free.size(); ++column)
        {
            const double stiffness = assembled.tangent.findValue(dof, uint(free[column]));
            const double scaled = (stiffness / referenceForce) * options.displacementScaleM;
            if (!std::isfinite(scaled))
                throw std::runtime_error("Nonfinite scaled TRUSS1 continuation tangent");
            result.jacobian[row][column] = scaled;
        }
    }
    return result;
}

RStructuralTrussArcLength::Trial RStructuralTrussArcLength::prepare(double increment, unsigned maxCorrections) const
{
    if (!finitePositive(increment) || maxCorrections == 0)
        throw std::invalid_argument("TRUSS1 continuation requires a positive increment and correction budget");
    const double nextLength = current.arcLength + increment;
    if (!std::isfinite(nextLength) || nextLength <= current.arcLength || current.sequence == UINT64_MAX)
        throw std::runtime_error("TRUSS1 continuation increment or sequence cannot be represented");

    const auto &orientation = current.tangent;
    auto predicted = current.coordinates;
    for (std::size_t index = 0; index < predicted.size(); ++index)
        predicted[index] += increment * orientation[index];
    if (predicted == current.coordinates || !std::isfinite(norm(predicted)))
        throw std::runtime_error("TRUSS1 continuation predictor is not representable");
    auto candidate = predicted;
    Vector offset(candidate.size());
    for (unsigned corrections = 0;; ++corrections)
    {
        auto trial = evaluate(candidate, orientation);
        const double equilibrium = norm(trial.residual);
        for (std::size_t index = 0; index < offset.size(); ++index)
            offset[index] = candidate[index] - predicted[index];
        trial.residual.back() = dot(orientation, offset);
        if (std::hypot(equilibrium, trial.residual.back()) <= options.normalizedTolerance)
        {
            if (!finitePositive(projectedAdvance(candidate, current.coordinates, orientation)))
                throw std::runtime_error("TRUSS1 arc-length corrector did not advance from the accepted point");
            Trial acceptedTrial;
            auto tangent = orientedTangent(trial.jacobian, orientation);
            acceptedTrial.candidate = {current.sequence + 1, std::move(candidate), std::move(tangent),
                                       nextLength, increment, equilibrium * referenceForce, corrections,
                                       current.coordinates, current.tangent};
            acceptedTrial.owner = owner;
            acceptedTrial.baseGeneration = generation;
            return acceptedTrial;
        }
        if (corrections == maxCorrections)
            throw std::runtime_error("TRUSS1 arc-length corrector did not converge");
        for (double &entry : trial.residual)
            entry = -entry;
        const auto correction = solveBordered(std::move(trial.jacobian), std::move(trial.residual));
        for (std::size_t index = 0; index < candidate.size(); ++index)
            candidate[index] += correction[index];
    }
}

void RStructuralTrussArcLength::replace(Point point)
{
    if (generation == UINT64_MAX)
        throw std::runtime_error("TRUSS1 continuation generation exhausted");
    current = std::move(point);
    ++generation;
}

void RStructuralTrussArcLength::commit(const Trial &trial)
{
    if (trial.owner.lock() != owner || trial.baseGeneration != generation)
        throw std::invalid_argument("Foreign or stale TRUSS1 continuation trial");
    replace(trial.candidate);
}

void RStructuralTrussArcLength::validateRestored(const Point &point) const
{
    const double tangentNorm = norm(point.tangent);
    const double previousTangentNorm = norm(point.previousTangent);
    if (point.coordinates.size() != current.coordinates.size() || point.tangent.size() != current.tangent.size()
        || point.previousCoordinates.size() != point.coordinates.size() || point.previousTangent.size() != point.tangent.size()
        || !std::isfinite(norm(point.coordinates)) || !std::isfinite(tangentNorm)
        || !std::isfinite(norm(point.previousCoordinates)) || !std::isfinite(previousTangentNorm)
        || std::abs(tangentNorm - 1.0) > 1e-10 || std::abs(previousTangentNorm - 1.0) > 1e-10
        || !std::isfinite(point.arcLength) || !std::isfinite(point.lastIncrement)
        || !std::isfinite(point.equilibriumResidualN) || point.equilibriumResidualN < 0.0)
        throw std::invalid_argument("Invalid TRUSS1 continuation checkpoint state");
    if (point.sequence <= 1 && (norm(point.previousCoordinates) != 0.0 || point.previousTangent != initialTangent))
        throw std::invalid_argument("TRUSS1 continuation checkpoint has the wrong initial predecessor");
    if (point.sequence == 0)
    {
        if (point.arcLength != 0.0 || point.lastIncrement != 0.0 || point.correctionIterations != 0
            || norm(point.coordinates) != 0.0 || point.tangent != initialTangent)
            throw std::invalid_argument("Invalid initial TRUSS1 continuation checkpoint state");
    }
    else if (!(point.lastIncrement > 0.0) || point.arcLength < point.lastIncrement
             || (point.sequence == 1 && point.arcLength != point.lastIncrement)
             || !(dot(point.tangent, point.previousTangent) > 0.0)
             || !finitePositive(projectedAdvance(point.coordinates,point.previousCoordinates,point.previousTangent)))
        throw std::invalid_argument("Invalid TRUSS1 continuation checkpoint increment or orientation");

    const auto values = evaluate(point.coordinates, point.tangent);
    const double normalizedResidual = norm(values.residual);
    const double reportedResidual = point.equilibriumResidualN / referenceForce;
    Vector offset(point.coordinates.size());
    for (std::size_t index = 0; index < offset.size(); ++index)
    {
        const double predicted = point.previousCoordinates[index] + point.lastIncrement * point.previousTangent[index];
        offset[index] = point.coordinates[index] - predicted;
    }
    if (!(std::hypot(normalizedResidual, dot(point.previousTangent, offset)) <= options.normalizedTolerance)
        || reportedResidual > options.normalizedTolerance
        || std::abs(normalizedResidual - reportedResidual) > options.normalizedTolerance)
        throw std::invalid_argument("TRUSS1 continuation checkpoint is outside equilibrium or its predictor plane");
    if (!satisfiesTangent(values.jacobian, point.tangent))
        throw std::invalid_argument("TRUSS1 continuation checkpoint tangent is inconsistent with equilibrium");
    if (point.sequence > 1)
    {
        const auto predecessor = evaluate(point.previousCoordinates, point.previousTangent);
        if (!(norm(predecessor.residual) <= options.normalizedTolerance)
            || !satisfiesTangent(predecessor.jacobian, point.previousTangent))
            throw std::invalid_argument("TRUSS1 continuation checkpoint predecessor is inconsistent with equilibrium");
    }
}

RModel RStructuralTrussArcLength::resultModel(const RModel &source) const
{
    if (modelSignature(source, passiveModel(source), options) != signature)
        throw std::invalid_argument("TRUSS1 continuation result source differs from the accepted model");
    auto displacement = displacements();
    const auto assembled = RStructuralTrussAssembly::evaluate(model.nodes, displacement, members, inputs);
    Vector axialForces;
    for (const auto &response : assembled.memberResponses)
        axialForces.push_back(response.axialForce);

    RModel result(source);
    result.removeAllVariables();
    RStructuralStaticTrussModel::publishMechanical(result, displacement, assembled.internalForces, axialForces);
    return result;
}

void RStructuralTrussArcLength::verifyResultModel(const RModel &candidate) const
{
    const auto expected = resultModel(candidate);
    constexpr auto mismatch = "Accepted continuation MODEL fields differ from its checkpoint";
    if (candidate.getNVariables() != expected.getNVariables())
        throw std::invalid_argument(mismatch);
    for (uint index = 0; index < expected.getNVariables(); ++index)
    {
        const auto &want = expected.getVariable(index);
        const uint position = candidate.findVariable(want.getType());
        if (position == RConstants::eod)
            throw std::invalid_argument(mismatch);
        const auto &got = candidate.getVariable(position);
        if (got.getApplyType() != want.getApplyType() || got.getUnits() != want.getUnits() ||
            got.getNVectors() != want.getNVectors() || got.getNValues() != want.getNValues())
            throw std::invalid_argument(mismatch);
        for (uint component = 0; component < want.getNVectors(); ++component)
            for (uint row = 0; row < want.getNValues(); ++row)
                if (got.getValue(component,row) != want.getValue(component,row))
                    throw std::invalid_argument(mismatch);
    }
}
