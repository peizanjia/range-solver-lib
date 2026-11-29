#include "rstructural_truss_dynamics.h"
#include "rmatrixsolver.h"
#include "rparallel_execution_context.h"

#include <QCryptographicHash>
#include <QDataStream>
#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <set>
#include <stdexcept>

namespace
{
double checkedFinite(double x)
{
    if (!std::isfinite(x)) throw std::invalid_argument("Mixed truss dynamics non-finite or overflowing value");
    return x;
}
void require(bool condition, const char *message)
{
    if (!condition) throw std::invalid_argument(message);
}
// Binary exponent arithmetic avoids an overflowing scale product or an
// underflowing intermediate division even when the final ratio is finite.
double scaledRatio(double value, double divisor1, double divisor2, int exponent = 0)
{
    if (value == 0.0) return value;
    int ev=0,e1=0,e2=0;
    const double mv=std::frexp(value,&ev),m1=std::frexp(divisor1,&e1),m2=std::frexp(divisor2,&e2);
    const double result=checkedFinite(std::scalbn(mv/m1/m2,ev-e1-e2+exponent));
    require(result != 0.0,"Mixed truss damping scale is not representable");
    return result;
}
void certifyDamping(std::vector<double> &c, std::size_t n)
{
    if (c.empty()) return;
    require(n <= std::numeric_limits<std::size_t>::max()/n && c.size() == n*n,
            "Mixed truss damping dimensions are invalid");
    for (double x:c) checkedFinite(x);
    std::vector<double> scale(n,1.0),factor(n*n,0.0);
    const double tolerance=128.0*std::numeric_limits<double>::epsilon()*double(n);
    for (std::size_t i=0;i<n;++i)
    {
        require(c[i*n+i] >= 0.0,"Mixed truss damping has a negative diagonal");
        if (c[i*n+i] == 0.0)
            for (std::size_t j=0;j<n;++j)
                require(c[i*n+j] == 0.0 && c[j*n+i] == 0.0,
                        "Mixed truss PSD damping has a nonzero zero-diagonal row");
        else scale[i]=std::sqrt(c[i*n+i]);
    }
    for (std::size_t i=0;i<n;++i) for (std::size_t j=0;j<i;++j)
    {
        const double a=scaledRatio(c[i*n+j],scale[i],scale[j]);
        const double b=scaledRatio(c[j*n+i],scale[i],scale[j]);
        require(std::abs(checkedFinite(a-b)) <= tolerance*std::max({1.0,std::abs(a),std::abs(b)}),
                "Mixed truss damping is not symmetric at local diagonal scale");
        // Freeze one exactly symmetric operator for residual, work and identity.
        if (c[i*n+j] != c[j*n+i])
            c[i*n+j]=c[j*n+i]=checkedFinite(.5*c[i*n+j]+.5*c[j*n+i]);
    }
    // Diagonal equilibration certifies each local block independently of an
    // unrelated very large physical coefficient elsewhere in the matrix.
    for (std::size_t i=0;i<n;++i) for (std::size_t j=0;j<=i;++j)
    {
        double pivot=scaledRatio(c[i*n+j],scale[i],scale[j]);
        for (std::size_t k=0;k<j;++k) pivot=checkedFinite(pivot-checkedFinite(factor[i*n+k]*factor[j*n+k]));
        if (i==j)
        {
            require(pivot >= -tolerance,"Mixed truss damping is indefinite");
            factor[i*n+i]=pivot > tolerance ? std::sqrt(pivot) : 0.0;
        }
        else if (factor[j*n+j] > 0.0) factor[i*n+j]=checkedFinite(pivot/factor[j*n+j]);
        else require(std::abs(pivot) <= tolerance,"Mixed truss semidefinite damping is indefinite");
    }
}
std::vector<double> dampingForce(const RStructuralTrussDynamicsSystem &system,
                                 const std::vector<double> &velocity)
{
    const std::size_t n=velocity.size();
    std::vector<double> result(n,0.0);
    if (!system.physicalDamping.empty())
        for (std::size_t i=0;i<n;++i) for (std::size_t j=0;j<n;++j)
            result[i]=checkedFinite(result[i]+checkedFinite(system.physicalDamping[i*n+j]*velocity[j]));
    return result;
}
double dampingPower(const RStructuralTrussDynamicsSystem &system,const std::vector<double> &velocity)
{
    if (system.physicalDamping.empty()) return 0.0;
    const auto n=velocity.size();
    double power=0.0,absoluteSum=0.0;
    for (std::size_t i=0;i<n;++i) for (std::size_t j=0;j<n;++j)
    {
        const double term=checkedFinite(checkedFinite(system.physicalDamping[i*n+j]*velocity[i])*velocity[j]);
        power=checkedFinite(power+term); absoluteSum=checkedFinite(absoluteSum+std::abs(term));
    }
    require(power >= -checkedFinite(128.0*std::numeric_limits<double>::epsilon()*double(n)*absoluteSum),
            "Mixed truss damping power is negative beyond local roundoff");
    return std::max(0.0,power);
}
double norm(const std::vector<double> &v)
{
    double n = 0.0;
    for (double x : v) n = checkedFinite(std::hypot(n,checkedFinite(x)));
    return n;
}
bool close(double a, double b, double relative = 128.0*std::numeric_limits<double>::epsilon())
{
    checkedFinite(a); checkedFinite(b);
    return std::fabs(checkedFinite(a-b)) <= checkedFinite(relative*std::max({1.0,std::fabs(a),std::fabs(b)}));
}
std::size_t motionDof(const RStructuralPrescribedMotion &motion)
{
    require(motion.target.dof == RDofType::UX || motion.target.dof == RDofType::UY ||
            motion.target.dof == RDofType::UZ,"Mixed truss motion requires UX/UY/UZ");
    const std::size_t axis = motion.target.dof == RDofType::UX ? 0 : motion.target.dof == RDofType::UY ? 1 : 2;
    return std::size_t(motion.target.nodeId)*3+axis;
}
void optionsValid(const RStructuralTrussDynamicsOptions &o)
{
    require(o.maxIterations > 0 && o.maxLineSearchIterations > 0 &&
            checkedFinite(o.absForceTol) >= 0.0 && checkedFinite(o.relForceTol) >= 0.0 &&
            o.absForceTol <= 1.0e-8 && o.relForceTol <= 1.0e-8 &&
            (o.absForceTol > 0.0 || o.relForceTol > 0.0) &&
            checkedFinite(o.linearRelativeTolerance) > 0.0 && o.linearRelativeTolerance < 1.0,
            "Invalid mixed truss dynamics convergence options");
}
double diagnostic(const RStructuralTrussDynamicsState &s)
{
    double error = checkedFinite(checkedFinite(s.storedEnergy+s.kineticEnergy)-s.initialTotalEnergy);
    for (double w : {s.cumulativeExternalWork,s.cumulativeSupportWork,
                     s.cumulativeElectricalWork,s.cumulativeLengthWork}) error = checkedFinite(error-w);
    require(checkedFinite(s.cumulativeDampingDissipation) >= 0.0,"Negative mixed truss cumulative damping dissipation");
    return checkedFinite(error+s.cumulativeDampingDissipation);
}
void accumulate(RStructuralTrussDynamicsState &s, const RStructuralTrussDynamicsWork &w)
{
    s.cumulativeExternalWork = checkedFinite(s.cumulativeExternalWork+w.externalWork);
    s.cumulativeSupportWork = checkedFinite(s.cumulativeSupportWork+w.supportWork);
    s.cumulativeElectricalWork = checkedFinite(s.cumulativeElectricalWork+w.electricalWork);
    s.cumulativeLengthWork = checkedFinite(s.cumulativeLengthWork+w.lengthWork);
    require(checkedFinite(w.dampingDissipation) >= 0.0,"Negative mixed truss step damping dissipation");
    s.cumulativeDampingDissipation = checkedFinite(s.cumulativeDampingDissipation+w.dampingDissipation);
}
struct Evaluation
{
    RStructuralTrussAssemblyResult assembly;
    std::vector<double> residual;
    double residualNorm = 0.0, scale = 0.0;
};
Evaluation evaluate(const RStructuralTrussDynamicsSystem &system,
                    const RStructuralTrussDynamicsState &state,
                    const std::vector<std::size_t> &freeDofs)
{
    Evaluation e;
    e.assembly = RStructuralTrussAssembly::evaluate(system.referenceNodes,state.displacements,
                                                   system.members,state.appliedInputs.memberInputs);
    const auto cv=dampingForce(system,state.velocities);
    double internal = 0.0, external = 0.0, inertia = 0.0, viscous = 0.0;
    for (std::size_t d : freeDofs)
    {
        const double ma = checkedFinite(system.nodalLumpedMass[d/3]*state.accelerations[d]);
        const double r = checkedFinite(checkedFinite(checkedFinite(ma+cv[d])+e.assembly.internalForces[d])-state.appliedInputs.externalForces[d]);
        e.residual.push_back(r);
        internal = checkedFinite(std::hypot(internal,e.assembly.internalForces[d]));
        external = checkedFinite(std::hypot(external,state.appliedInputs.externalForces[d]));
        inertia = checkedFinite(std::hypot(inertia,ma));
        viscous = checkedFinite(std::hypot(viscous,cv[d]));
    }
    e.residualNorm = norm(e.residual);
    e.scale = std::max({internal,external,inertia,viscous});
    return e;
}
std::vector<double> linearSolve(const RSparseMatrix &matrix, const std::vector<double> &rhs,
                                double relativeTolerance)
{
    const uint n = uint(rhs.size());
    double matrixScale = 0.0;
    for (uint i=0;i<n;++i)
        for (uint j=0;j<matrix.getNColumns(i);++j)
            matrixScale = std::max(matrixScale,std::fabs(checkedFinite(matrix.getValue(i,j))));
    require(matrixScale > 0.0,"Mixed truss effective tangent is zero");
    // Keep the legacy GMRES squared-norm implementation away from overflowing
    // matrix magnitudes; certification below uses the original matrix/rhs.
    RSparseMatrix scaled;
    scaled.setNRows(n);
    RRVector b(n,0.0), x(n,0.0);
    double matrixNorm = 0.0;
    for (uint i=0;i<n;++i)
    {
        b[i] = checkedFinite(rhs[i]/matrixScale);
        const auto columns = matrix.getRowIndexes(i);
        for (uint j=0;j<columns.size();++j)
        {
            const double entry = checkedFinite(matrix.getValue(i,j)/matrixScale);
            scaled.addValue(i,columns[j],entry);
            matrixNorm = checkedFinite(std::hypot(matrixNorm,entry));
        }
    }
    const double scaledNorm = norm(std::vector<double>(b.begin(),b.end()));
    require(scaledNorm > 0.0,"Mixed truss linear rhs lost representability");
    require(checkedFinite(scaledNorm*scaledNorm) > 0.0,"Mixed truss native linear norm underflow");
    const double equationScale = checkedFinite(1.0e9/std::fabs(scaledNorm/matrixNorm));
    require(equationScale > 0.0,"Mixed truss native equation scale underflow");
    checkedFinite(checkedFinite(scaledNorm*equationScale)*checkedFinite(scaledNorm*equationScale));
    RMatrixSolverConf conf(RMatrixSolverConf::GMRES);
    conf.setNInnerIterations(std::min<uint>(n,100));
    conf.setNOuterIterations(std::max<uint>(100,n));
    require(relativeTolerance*0.1 > 0.0,"Mixed truss linear tolerance underflow");
    conf.setSolverCvgValue(relativeTolerance*0.1);
    conf.setOutputFrequency(0);
    RMatrixSolver solver(conf);
    solver.disableConvergenceLogFile();
    {
        // This pure axial driver must return identical accepted binary64 state
        // on retry and cold restart. Legacy GMRES merges worker-local dot
        // products in scheduling order, so only its solve runs serially.
        // The caller's model policy/identity is retained; RAII restores its
        // OpenMP thread count and dynamic setting, including on solve failure.
        RParallelExecutionConfig deterministic;
        deterministic.setMode(RParallelExecutionMode::SerialDeterministic);
        const RParallelExecutionContext execution(deterministic);
        solver.solve(scaled,b,x,R_MATRIX_PRECONDITIONER_NONE);
    }
    std::vector<double> result(x.begin(),x.end()), residual(n,0.0);
    for (uint i=0;i<n;++i)
    {
        checkedFinite(result[i]);
        double ax = 0.0;
        const auto columns = matrix.getRowIndexes(i);
        for (uint j=0;j<columns.size();++j)
            ax = checkedFinite(ax+checkedFinite(matrix.getValue(i,j)*result[columns[j]]));
        residual[i] = checkedFinite(ax-rhs[i]);
    }
    if (norm(residual) > checkedFinite(relativeTolerance*norm(rhs)))
        throw std::runtime_error("Mixed truss GMRES failed fresh linear residual certification");
    return result;
}
}

RStructuralTrussDynamics::RStructuralTrussDynamics(const RStructuralTrussDynamicsSystem &input)
    : system(input)
{
    require(!system.referenceNodes.empty() && system.referenceNodes.size() <= std::numeric_limits<uint>::max()/3,
            "Mixed truss dynamics requires a nonempty representable node array");
    const std::size_t n = 3*system.referenceNodes.size();
    require(system.nodalLumpedMass.size() == system.referenceNodes.size() &&
            system.prescribedMask.size() == n && system.fixedPrescribedDisplacements.size() == n,
            "Mixed truss system dimensions are invalid");
    certifyDamping(system.physicalDamping,n);
    zeroDamping=std::all_of(system.physicalDamping.begin(),system.physicalDamping.end(),
                            [](double x) {return x == 0.0;});
    for (const auto &node : system.referenceNodes) for (double x : node) checkedFinite(x);
    for (double m : system.nodalLumpedMass) require(checkedFinite(m) >= 0.0,"Negative mixed truss mass");
    std::set<QString> motionIds;
    std::set<std::size_t> motionDofs;
    for (const auto &motion : system.prescribedMotions)
    {
        motion.validate();
        const auto d = motionDof(motion);
        require(d < n && system.prescribedMask[d] && motionIds.insert(motion.id).second &&
                motionDofs.insert(d).second,"Invalid or duplicate mixed truss prescribed motion ownership");
    }
    for (std::size_t d=0;d<n;++d)
    {
        checkedFinite(system.fixedPrescribedDisplacements[d]);
        if (!system.prescribedMask[d])
        {
            require(system.nodalLumpedMass[d/3] > 0.0,"Every free mixed truss DOF requires positive mass");
            freeDofs.push_back(d);
        }
        if (!system.prescribedMask[d] || motionDofs.count(d))
            require(system.fixedPrescribedDisplacements[d] == 0.0,"Ambiguous fixed prescribed displacement ownership");
    }
    // Validate frozen data alone. The initial physical geometry and real
    // electrical/length boundary are evaluated only by initialize.
    std::set<std::uint64_t> memberIds;
    for (const auto &member : system.members)
    {
        require(member.physicalElementId != 0 && memberIds.insert(member.physicalElementId).second &&
                member.node1 < system.referenceNodes.size() && member.node2 < system.referenceNodes.size() &&
                member.node1 != member.node2,"Invalid mixed truss frozen member identity/connectivity");
        RStructuralTrussVector3 chord{};
        for (std::size_t axis=0;axis<3;++axis)
            chord[axis] = checkedFinite(system.referenceNodes[member.node2][axis]-system.referenceNodes[member.node1][axis]);
        require(checkedFinite(std::hypot(chord[0],chord[1],chord[2])) > 0.0,"Zero mixed truss reference chord");
        if (const auto *passive = std::get_if<RStructuralTrussPassiveLaw>(&member.law))
        {
            require(checkedFinite(passive->referenceLength) > 0.0 && checkedFinite(passive->axialRigidity) > 0.0,
                    "Invalid frozen passive rod law");
            require(checkedFinite(passive->axialRigidity/passive->referenceLength) > 0.0,
                    "Unrepresentable frozen passive rod stiffness");
        }
        else if (const auto *piezo = std::get_if<RStructuralTrussPiezoLaw>(&member.law))
        {
            require(checkedFinite(piezo->referenceLength) > 0.0 && checkedFinite(piezo->axialStiffness) > 0.0 &&
                    checkedFinite(piezo->capacitance) > 0.0,"Invalid frozen piezo rod law");
            checkedFinite(piezo->coupling);
        }
        else
        {
            const auto &cable = std::get<RStructuralTrussCableLaw>(member.law);
            require(checkedFinite(cable.initialTension) >= 0.0 && checkedFinite(cable.axialRigidity) > 0.0,
                    "Invalid frozen cable law");
        }
    }
    QByteArray bytes;
    QDataStream stream(&bytes,QIODevice::WriteOnly);
    stream.setVersion(QDataStream::Qt_5_0);
    stream.setFloatingPointPrecision(QDataStream::DoublePrecision);
    stream << QStringLiteral("mixed-truss-dynamics-v1") << quint64(system.referenceNodes.size());
    for (const auto &node : system.referenceNodes) for (double x : node) stream << x;
    stream << quint64(system.members.size());
    for (const auto &m : system.members)
    {
        stream << quint64(m.physicalElementId) << quint64(m.node1) << quint64(m.node2) << quint64(m.law.index());
        if (const auto *law = std::get_if<RStructuralTrussPassiveLaw>(&m.law)) stream << law->referenceLength << law->axialRigidity;
        else if (const auto *law = std::get_if<RStructuralTrussPiezoLaw>(&m.law))
            stream << law->referenceLength << law->axialStiffness << law->coupling << law->capacitance;
        else { const auto &cableLaw = std::get<RStructuralTrussCableLaw>(m.law); stream << cableLaw.initialTension << cableLaw.axialRigidity; }
    }
    for (double m : system.nodalLumpedMass) stream << m;
    for (std::size_t d=0;d<n;++d) stream << bool(system.prescribedMask[d]) << system.fixedPrescribedDisplacements[d];
    stream << quint64(system.prescribedMotions.size());
    for (const auto &motion : system.prescribedMotions)
    {
        stream << motion.id << quint64(motion.target.nodeId) << quint64(motion.target.dof) << quint64(motion.knots.size());
        for (const auto &k : motion.knots) stream << k.time << k.displacement << k.velocity << k.acceleration;
    }
    // Preserve the legacy bytes exactly when no physical damping was supplied.
    if (!system.physicalDamping.empty())
    {
        stream << QStringLiteral("physical-damping-v1") << quint64(n);
        for (double c:system.physicalDamping) stream << c;
    }
    require(stream.status() == QDataStream::Ok,"Cannot encode mixed truss system identity");
    identity = QCryptographicHash::hash(bytes,QCryptographicHash::Sha256);
}

void RStructuralTrussDynamics::prescribed(double time, std::vector<double> &q,
                                        std::vector<double> &v, std::vector<double> &a) const
{
    checkedFinite(time);
    for (std::size_t d=0;d<q.size();++d) if (system.prescribedMask[d])
    { q[d] = system.fixedPrescribedDisplacements[d]; v[d] = a[d] = 0.0; }
    for (const auto &motion : system.prescribedMotions)
    {
        // The shared analytic evaluator accepts bounded endpoint roundoff,
        // while rejecting genuine extrapolation. A stricter gate here would
        // reject an ordinary decimal-step schedule at its final knot.
        const auto value = motion.evaluate(time);
        const auto d = motionDof(motion);
        q[d] = checkedFinite(value.displacement); v[d] = checkedFinite(value.velocity); a[d] = checkedFinite(value.acceleration);
    }
}

void RStructuralTrussDynamics::validateInputs(const RStructuralTrussDynamicsInputs &inputs) const
{
    require(inputs.memberInputs.size() == system.members.size() &&
            inputs.externalForces.size() == system.prescribedMask.size(),"Mixed truss input dimensions are invalid");
    for (double f : inputs.externalForces) checkedFinite(f);
    require(inputs.rightExternalForces.empty() || inputs.rightExternalForces.size() == inputs.externalForces.size(),
            "Mixed truss endpoint force dimensions are invalid");
    for (double f : inputs.rightExternalForces) checkedFinite(f);
    // Assembly validates the law/input pairing at the actual evaluation geometry.
    for (std::size_t i=0;i<inputs.memberInputs.size();++i)
    {
        const auto &law = system.members[i].law;
        const auto &command = inputs.memberInputs[i];
        if (std::holds_alternative<RStructuralTrussPassiveLaw>(law))
            require(std::holds_alternative<RStructuralTrussNoInput>(command),"Passive rod input mismatch");
        else if (std::holds_alternative<RStructuralTrussPiezoLaw>(law))
        {
            require(std::holds_alternative<RStructuralTrussVoltage>(command) ||
                    std::holds_alternative<RStructuralTrussCharge>(command),"Piezo input mismatch");
            if (const auto *c = std::get_if<RStructuralTrussVoltage>(&command)) checkedFinite(c->value);
            else checkedFinite(std::get<RStructuralTrussCharge>(command).value);
        }
        else
        {
            require(std::holds_alternative<RStructuralTrussCableLength>(command),"Cable input mismatch");
            require(checkedFinite(std::get<RStructuralTrussCableLength>(command).value) > 0.0,"Invalid cable held length");
        }
    }
}

void RStructuralTrussDynamics::observe(RStructuralTrussDynamicsState &s,
                                     const RStructuralTrussAssemblyResult &assembly) const
{
    s.storedEnergy = assembly.storedEnergy;
    s.kineticEnergy = 0.0;
    s.reactions.resize(s.displacements.size());
    const auto cv=dampingForce(system,s.velocities);
    for (std::size_t d=0;d<s.displacements.size();++d)
    {
        s.reactions[d] = checkedFinite(checkedFinite(checkedFinite(system.nodalLumpedMass[d/3]*s.accelerations[d])+cv[d])+
                               checkedFinite(assembly.internalForces[d]-s.appliedInputs.externalForces[d]));
        const double root = checkedFinite(std::sqrt(system.nodalLumpedMass[d/3])*s.velocities[d]);
        s.kineticEnergy = checkedFinite(s.kineticEnergy+checkedFinite((0.5*root)*root));
    }
}

RStructuralTrussAssemblyResult RStructuralTrussDynamics::validateState(const RStructuralTrussDynamicsState &s) const
{
    const auto n = system.prescribedMask.size();
    require(s.systemIdentity == identity && s.displacements.size() == n && s.velocities.size() == n &&
            s.accelerations.size() == n && s.reactions.size() == n,"Mixed truss accepted state identity or dimensions mismatch");
    checkedFinite(s.time);
    for (std::size_t d=0;d<n;++d) { checkedFinite(s.displacements[d]); checkedFinite(s.velocities[d]); checkedFinite(s.accelerations[d]); checkedFinite(s.reactions[d]); }
    validateInputs(s.appliedInputs);
    require(s.appliedInputs.rightExternalForces.empty(),"Accepted mixed truss state contains unfinished endpoint forces");
    auto q = s.displacements, v = s.velocities, a = s.accelerations;
    prescribed(s.time,q,v,a);
    for (std::size_t d=0;d<n;++d) if (system.prescribedMask[d])
        require(close(q[d],s.displacements[d]) && close(v[d],s.velocities[d]) && close(a[d],s.accelerations[d]),
                "Accepted support kinematics disagree with frozen motion");
    const auto e = evaluate(system,s,freeDofs);
    require(e.residualNorm <= checkedFinite(1.0e-8+1.0e-8*e.scale),"Accepted acceleration is inconsistent with old applied inputs");
    auto observed = s;
    observe(observed,e.assembly);
    require(close(observed.storedEnergy,s.storedEnergy) && close(observed.kineticEnergy,s.kineticEnergy) &&
            checkedFinite(s.storedEnergy) >= 0.0 && checkedFinite(s.kineticEnergy) >= 0.0 && checkedFinite(s.initialTotalEnergy) >= 0.0,
            "Accepted energy observation is inconsistent");
    for (std::size_t d=0;d<n;++d) require(close(observed.reactions[d],s.reactions[d]),"Accepted reaction observation is inconsistent");
    diagnostic(s); // Certifies all cumulative work fields and their arithmetic.
    require(!zeroDamping || s.cumulativeDampingDissipation == 0.0,
            "Accepted zero-damping system contains nonzero damping dissipation");
    return e.assembly;
}

RStructuralTrussDynamicsState RStructuralTrussDynamics::initialize(double time,
    const std::vector<double> &q, const std::vector<double> &v, const RStructuralTrussDynamicsInputs &inputs) const
{
    const auto n = system.prescribedMask.size();
    require(q.size() == n && v.size() == n,"Mixed truss initial state dimensions are invalid");
    validateInputs(inputs);
    require(inputs.rightExternalForces.empty(),"Mixed truss initialize requires one actual endpoint force");
    RStructuralTrussDynamicsState s;
    s.time = checkedFinite(time); s.displacements = q; s.velocities = v;
    s.accelerations.assign(n,0.0); s.appliedInputs = inputs; s.systemIdentity = identity;
    for (std::size_t d=0;d<n;++d) { checkedFinite(q[d]); checkedFinite(v[d]); }
    prescribed(time,s.displacements,s.velocities,s.accelerations);
    for (std::size_t d=0;d<n;++d) if (system.prescribedMask[d])
        require(close(q[d],s.displacements[d]) && close(v[d],s.velocities[d]),"Initial prescribed q/v mismatch");
    const auto assembly = RStructuralTrussAssembly::evaluate(system.referenceNodes,s.displacements,system.members,inputs.memberInputs);
    const auto cv=dampingForce(system,s.velocities);
    for (std::size_t d : freeDofs)
        s.accelerations[d] = checkedFinite(checkedFinite(checkedFinite(inputs.externalForces[d]-assembly.internalForces[d])-cv[d])/system.nodalLumpedMass[d/3]);
    observe(s,assembly);
    s.initialTotalEnergy = checkedFinite(s.storedEnergy+s.kineticEnergy);
    validateState(s);
    return s;
}

RStructuralTrussAssemblyResult RStructuralTrussDynamics::certifyAcceptedState(
    const RStructuralTrussDynamicsState &accepted) const
{
    return validateState(accepted);
}

RStructuralTrussDynamicsResult RStructuralTrussDynamics::refresh(const RStructuralTrussDynamicsState &accepted,
    const RStructuralTrussDynamicsInputs &inputs) const
{
    const auto old = validateState(accepted);
    validateInputs(inputs);
    require(inputs.rightExternalForces.empty(),"Mixed truss refresh requires one actual left endpoint force");
    for (std::size_t i=0;i<system.members.size();++i)
        require(accepted.appliedInputs.memberInputs[i].index() == inputs.memberInputs[i].index(),
                "Mixed truss voltage/charge boundary kind switching is unavailable");
    RStructuralTrussDynamicsResult result;
    auto &s = result.candidate;
    s = accepted; s.appliedInputs = inputs;
    const auto right = RStructuralTrussAssembly::evaluate(system.referenceNodes,s.displacements,system.members,inputs.memberInputs);
    for (std::size_t i=0;i<system.members.size();++i)
    {
        const double jump = checkedFinite(right.memberResponses[i].storedEnergy-old.memberResponses[i].storedEnergy);
        if (std::holds_alternative<RStructuralTrussPiezoLaw>(system.members[i].law))
            result.jumpWork.electricalWork = checkedFinite(result.jumpWork.electricalWork+jump);
        else if (std::holds_alternative<RStructuralTrussCableLaw>(system.members[i].law))
            result.jumpWork.lengthWork = checkedFinite(result.jumpWork.lengthWork+jump);
    }
    const auto cv=dampingForce(system,s.velocities);
    for (std::size_t d : freeDofs)
        s.accelerations[d] = checkedFinite(checkedFinite(checkedFinite(inputs.externalForces[d]-right.internalForces[d])-cv[d])/system.nodalLumpedMass[d/3]);
    observe(s,right); accumulate(s,result.jumpWork);
    result.residualNorm = evaluate(system,s,freeDofs).residualNorm;
    result.energyBalanceError = diagnostic(s);
    validateState(s);
    return result;
}

RStructuralTrussDynamicsResult RStructuralTrussDynamics::trialStep(const RStructuralTrussDynamicsState &accepted,
    const RStructuralTrussDynamicsInputs &inputs, double dt, const RStructuralTrussDynamicsOptions &options) const
{
    // Retain the original regular-step arithmetic and requested-dt semantics.
    return trialInterval(accepted,inputs,dt,checkedFinite(accepted.time+dt),options);
}

RStructuralTrussDynamicsResult RStructuralTrussDynamics::trialStepOnGrid(
    const RStructuralTrussDynamicsState &accepted,const RStructuralTrussDynamicsInputs &inputs,
    double time0,std::uint64_t stepIndex,double nominalDt,const RStructuralTrussDynamicsOptions &options) const
{
    require(std::isfinite(time0) && std::isfinite(nominalDt) && nominalDt > 0.0 &&
            stepIndex > 0 && stepIndex <= (std::uint64_t(1)<<53),"Invalid mixed truss canonical grid");
    const double left=checkedFinite(stepIndex == 1 ? time0 : time0+double(stepIndex-1)*nominalDt);
    const double right=checkedFinite(time0+double(stepIndex)*nominalDt);
    require(std::memcmp(&accepted.time,&left,sizeof(double)) == 0,
            "Mixed truss accepted time differs from preceding canonical endpoint");
    return trialInterval(accepted,inputs,checkedFinite(right-left),right,options);
}

RStructuralTrussDynamicsResult RStructuralTrussDynamics::trialInterval(
    const RStructuralTrussDynamicsState &accepted,const RStructuralTrussDynamicsInputs &inputs,
    double dt,double endTime,const RStructuralTrussDynamicsOptions &options) const
{
    optionsValid(options);
    require(checkedFinite(dt) > 0.0,"Mixed truss dt must be positive");
    require(checkedFinite(endTime) > accepted.time,"Mixed truss dt does not advance representable time");
    const double dt2 = checkedFinite(dt*dt);
    const double coefficient = checkedFinite(4.0/dt2);
    require(dt2 > 0.0 && coefficient > 0.0,"Mixed truss Newmark time scale is not representable");
    validateInputs(inputs);
    auto leftInputs=inputs;
    leftInputs.rightExternalForces.clear();
    auto result = refresh(accepted,leftInputs);
    const auto start = result.candidate;
    const auto rightAssembly = RStructuralTrussAssembly::evaluate(system.referenceNodes,start.displacements,system.members,inputs.memberInputs);
    auto &s = result.candidate;
    s.time = endTime;
    if (!inputs.rightExternalForces.empty()) s.appliedInputs.externalForces=inputs.rightExternalForces;
    const auto n = s.displacements.size();
    std::vector<double> predictor(n,0.0), velocityPredictor(n,0.0);
    for (std::size_t d : freeDofs)
    {
        predictor[d] = checkedFinite(checkedFinite(start.displacements[d]+checkedFinite(dt*start.velocities[d]))+
                              checkedFinite((0.25*dt2)*start.accelerations[d]));
        velocityPredictor[d] = checkedFinite(start.velocities[d]+checkedFinite((0.5*dt)*start.accelerations[d]));
        s.displacements[d] = predictor[d];
        s.accelerations[d] = 0.0;
    }
    prescribed(endTime,s.displacements,s.velocities,s.accelerations);
    auto kinematics = [&](RStructuralTrussDynamicsState &trial) {
        for (std::size_t d : freeDofs)
        {
            // Acceleration is the Newmark correction variable. Recovering it
            // by subtracting rounded O(q) displacements loses the small O(dt²)
            // correction and can make a valid force tolerance unattainable.
            trial.displacements[d] = checkedFinite(predictor[d]+checkedFinite((0.25*dt2)*trial.accelerations[d]));
            trial.velocities[d] = checkedFinite(velocityPredictor[d]+checkedFinite((0.5*dt)*trial.accelerations[d]));
        }
    };
    auto tolerance = [&](const Evaluation &e) { return checkedFinite(options.absForceTol+checkedFinite(options.relForceTol*e.scale)); };
    for (;;)
    {
        kinematics(s);
        const auto e = evaluate(system,s,freeDofs);
        if (e.residualNorm <= tolerance(e)) break;
        if (result.iterations >= options.maxIterations)
            throw std::runtime_error("Mixed truss Newton iteration limit exceeded");
        RSparseMatrix tangent;
        tangent.setNRows(uint(freeDofs.size()));
        std::vector<std::size_t> map(n,n);
        for (std::size_t i=0;i<freeDofs.size();++i) map[freeDofs[i]] = i;
        for (std::size_t i=0;i<freeDofs.size();++i)
        {
            const uint d = uint(freeDofs[i]);
            const auto columns = e.assembly.tangent.getRowIndexes(d);
            for (uint j=0;j<columns.size();++j) if (map[columns[j]] != n)
                tangent.addValue(uint(i),uint(map[columns[j]]),e.assembly.tangent.getValue(d,j));
            if (!system.physicalDamping.empty())
                for (std::size_t j=0;j<freeDofs.size();++j)
                {
                    // This legacy scaled tangent equals
                    // (M+.5*h*C+.25*h*h*K)/(.25*h*h).
                    const double entry=scaledRatio(system.physicalDamping[std::size_t(d)*n+freeDofs[j]],dt,1.0,1);
                    if (entry != 0.0)
                    {
                        checkedFinite(tangent.findValue(uint(i),uint(j))+entry);
                        tangent.addValue(uint(i),uint(j),entry);
                    }
                }
            checkedFinite(tangent.findValue(uint(i),uint(i))+checkedFinite(coefficient*system.nodalLumpedMass[d/3]));
            tangent.addValue(uint(i),uint(i),coefficient*system.nodalLumpedMass[d/3]);
        }
        auto rhs = e.residual;
        for (double &r : rhs) r = -r;
        const auto increment = linearSolve(tangent,rhs,options.linearRelativeTolerance);
        bool reduced = false;
        double alpha = 1.0;
        for (std::size_t line=0;line<options.maxLineSearchIterations;++line)
        {
            auto trial = s;
            for (std::size_t i=0;i<freeDofs.size();++i)
                trial.accelerations[freeDofs[i]] = checkedFinite(s.accelerations[freeDofs[i]]+
                    checkedFinite(coefficient*checkedFinite(alpha*increment[i])));
            kinematics(trial);
            // Malformed/overflowing candidates propagate; they are never turned
            // into convergence or silently hidden by a catch-all line search.
            const auto trialEvaluation = evaluate(system,trial,freeDofs);
            if (trialEvaluation.residualNorm <= (1.0-1.0e-4*alpha)*e.residualNorm ||
                trialEvaluation.residualNorm <= tolerance(trialEvaluation))
            { s = std::move(trial); reduced = true; break; }
            alpha *= 0.5;
        }
        if (!reduced) throw std::runtime_error("Mixed truss Newton free residual merit line search failed");
        ++result.iterations;
    }
    kinematics(s);
    const auto fresh = evaluate(system,s,freeDofs);
    if (fresh.residualNorm > tolerance(fresh))
        throw std::runtime_error("Mixed truss failed fresh physical residual certification");
    observe(s,fresh.assembly);
    result.residualNorm = fresh.residualNorm;
    std::vector<double> meanVelocity(n,0.0);
    for (std::size_t d=0;d<n;++d)
    {
        const double meanForce=inputs.rightExternalForces.empty() ? inputs.externalForces[d] :
            checkedFinite(.5*start.appliedInputs.externalForces[d]+.5*s.appliedInputs.externalForces[d]);
        result.stepWork.externalWork = checkedFinite(result.stepWork.externalWork+
            checkedFinite(meanForce*checkedFinite(s.displacements[d]-start.displacements[d])));
        meanVelocity[d]=checkedFinite(.5*start.velocities[d]+.5*s.velocities[d]);
        if (system.prescribedMask[d])
            result.stepWork.supportWork = checkedFinite(result.stepWork.supportWork+checkedFinite((0.5*dt)*
                checkedFinite(checkedFinite(start.reactions[d]*start.velocities[d])+checkedFinite(s.reactions[d]*s.velocities[d]))));
    }
    result.stepWork.dampingDissipation=checkedFinite(dt*dampingPower(system,meanVelocity));
    for (std::size_t i=0;i<system.members.size();++i)
        if (const auto *voltage = std::get_if<RStructuralTrussVoltage>(&inputs.memberInputs[i]))
            result.stepWork.electricalWork = checkedFinite(result.stepWork.electricalWork+checkedFinite(voltage->value*
                checkedFinite(fresh.assembly.memberResponses[i].electrical->conductorCharge-
                       rightAssembly.memberResponses[i].electrical->conductorCharge)));
    accumulate(s,result.stepWork);
    result.energyBalanceError = diagnostic(s);
    validateState(s);
    return result;
}
