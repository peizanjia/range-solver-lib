#ifndef RSTRUCTURAL_TRUSS_ARC_LENGTH_H
#define RSTRUCTURAL_TRUSS_ARC_LENGTH_H

#include <QByteArray>

#include <cstdint>
#include <memory>
#include <vector>

#include "rstructural_static_truss_model.h"
#include "rstructural_truss_assembly.h"

class RModel;

//! Pseudo-arclength continuation of passive TRUSS1 statics under proportional nodal loads.
class RStructuralTrussArcLength
{
public:
    struct Options
    {
        double displacementScaleM = 1.0;
        double normalizedTolerance = 5e-13;
    };

    struct Point
    {
        std::uint64_t sequence = 0;
        //! Free translations divided by displacementScaleM, followed by the dimensionless load multiplier.
        std::vector<double> coordinates;
        std::vector<double> tangent; //!< Unit tangent in the same coordinates, oriented from the previous point.
        double arcLength = 0.0; //!< Sum of the accepted dimensionless predictor increments.
        double lastIncrement = 0.0;
        double equilibriumResidualN = 0.0; //!< Euclidean norm on the free mechanical degrees of freedom.
        unsigned correctionIterations = 0;
        //! The accepted predecessor certifies the predictor plane and the forward orientation.
        std::vector<double> previousCoordinates;
        std::vector<double> previousTangent;
    };

    class Trial
    {
    public:
        const Point &point() const { return candidate; }

    private:
        friend class RStructuralTrussArcLength;
        Point candidate;
        std::weak_ptr<const char> owner;
        std::uint64_t baseGeneration = 0;
    };

    //! Starts at zero displacement and load. Homogeneous supports, nonzero free loading and at most 128 free DOFs.
    explicit RStructuralTrussArcLength(const RModel &source, Options options);
    RStructuralTrussArcLength(const RStructuralTrussArcLength &) = delete;
    RStructuralTrussArcLength &operator=(const RStructuralTrussArcLength &) = delete;

    const Point &accepted() const { return current; }
    const std::vector<std::size_t> &freeDofs() const { return free; } //!< Flat xyz indices in source node order.
    std::vector<double> displacements() const; //!< Full xyz displacements in m at the accepted point.

    //! Attempt a step without changing the accepted state. After a failure, retry with another increment or correction budget.
    Trial prepare(double increment, unsigned maxCorrections = 12) const;
    //! A trial may be committed once, by its originating run at the same accepted generation.
    void commit(const Trial &trial);

    QByteArray checkpoint() const;
    //! Check integrity, compatible mechanics and equilibrium before replacing accepted state.
    void restore(const QByteArray &bytes);
    //! Return a separate RModel carrying the committed mechanical solution.
    //! Its input loads remain the reference pattern. Read the multiplier from accepted().
    RModel resultModel(const RModel &source) const;
    //! Check the physical source identity and all persisted mechanical fields of the accepted point.
    void verifyResultModel(const RModel &candidate) const;

private:
    struct Evaluation;
    Evaluation evaluate(const std::vector<double> &coordinates, const std::vector<double> &border) const;
    std::vector<double> fullDisplacements(const std::vector<double> &coordinates) const;
    void validateRestored(const Point &point) const;
    void replace(Point point);

    Options options;
    RStructuralStaticTrussModelData model;
    std::vector<RStructuralTrussMember> members;
    std::vector<RStructuralTrussInput> inputs;
    std::vector<std::size_t> free;
    double referenceForce = 0.0;
    QByteArray signature;
    std::vector<double> initialTangent;
    Point current;
    const std::shared_ptr<const char> owner = std::make_shared<const char>(0);
    std::uint64_t generation = 0;
};

#endif
