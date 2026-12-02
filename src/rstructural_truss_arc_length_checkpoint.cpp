#include "rstructural_truss_arc_length.h"

#include <QCryptographicHash>
#include <QDataStream>
#include <QIODevice>

#include <array>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <utility>

namespace
{
constexpr quint32 checkpointMagic = 0x52544143u; // "RTAC"
constexpr quint32 checkpointVersion = 1u;
constexpr qsizetype signatureBytes = 32;
constexpr qsizetype checksumBytes = 32;
constexpr std::size_t minimumCoordinateCount = 2;
constexpr std::size_t maximumCoordinateCount = 129;

void configureStream(QDataStream &stream)
{
    stream.setVersion(QDataStream::Qt_6_0);
    stream.setByteOrder(QDataStream::BigEndian);
    stream.setFloatingPointPrecision(QDataStream::DoublePrecision);
}

qsizetype checkpointSize(std::size_t coordinateCount)
{
    // Header, raw signature, sequence, four binary64 vectors, three binary64 scalars,
    // correction count, and raw trailing SHA-256. The bounded dimension keeps this small.
    constexpr qsizetype fixedBytes = 3 * qsizetype(sizeof(quint32)) + signatureBytes +
        qsizetype(sizeof(quint64)) + 3 * qsizetype(sizeof(double)) +
        qsizetype(sizeof(quint32)) + checksumBytes;
    return fixedBytes + qsizetype(4 * coordinateCount * sizeof(double));
}

std::size_t checkedCoordinateCount(std::size_t count, const char *message)
{
    if (count < minimumCoordinateCount || count > maximumCoordinateCount)
        throw std::invalid_argument(message);
    return count;
}

[[noreturn]] void invalidCheckpoint(const char *message)
{
    throw std::invalid_argument(message);
}
}

QByteArray RStructuralTrussArcLength::checkpoint() const
{
    const std::size_t coordinateCount = checkedCoordinateCount(
        current.coordinates.size(), "Arc-length checkpoint has an invalid coordinate count.");
    if (current.tangent.size() != coordinateCount || current.previousCoordinates.size() != coordinateCount
        || current.previousTangent.size() != coordinateCount || signature.size() != signatureBytes)
        throw std::logic_error("Arc-length checkpoint state or model signature is inconsistent.");
    if (current.correctionIterations > std::numeric_limits<quint32>::max())
        throw std::overflow_error("Arc-length correction count cannot be encoded.");

    const qsizetype expectedSize = checkpointSize(coordinateCount);
    QByteArray payload;
    QDataStream stream(&payload, QIODevice::WriteOnly);
    configureStream(stream);

    stream << checkpointMagic << checkpointVersion << quint32(coordinateCount);
    if (stream.writeRawData(signature.constData(), int(signatureBytes)) != signatureBytes)
        throw std::runtime_error("Could not encode the arc-length model signature.");
    stream << quint64(current.sequence);
    for (double value : current.coordinates)
        stream << value;
    for (double value : current.tangent)
        stream << value;
    for (double value : current.previousCoordinates)
        stream << value;
    for (double value : current.previousTangent)
        stream << value;
    stream << current.arcLength << current.lastIncrement << current.equilibriumResidualN
           << quint32(current.correctionIterations);

    if (stream.status() != QDataStream::Ok || payload.size() != expectedSize-checksumBytes)
        throw std::runtime_error("Could not encode the arc-length checkpoint payload.");

    const QByteArray checksum = QCryptographicHash::hash(payload, QCryptographicHash::Sha256);
    if (checksum.size() != checksumBytes)
        throw std::runtime_error("Could not calculate the arc-length checkpoint checksum.");
    payload.append(checksum.constData(), checksum.size());
    if (payload.size() != expectedSize)
        throw std::runtime_error("Arc-length checkpoint has an unexpected encoded length.");
    return payload;
}

void RStructuralTrussArcLength::restore(const QByteArray &bytes)
{
    const std::size_t coordinateCount = checkedCoordinateCount(
        current.coordinates.size(), "Arc-length receiver has an invalid coordinate count.");
    if (signature.size() != signatureBytes)
        invalidCheckpoint("Arc-length receiver has an invalid model signature.");

    const qsizetype expectedSize = checkpointSize(coordinateCount);
    if (bytes.size() != expectedSize)
        invalidCheckpoint("Arc-length checkpoint has an invalid length.");

    const qsizetype payloadSize = expectedSize-checksumBytes;
    const QByteArray payload = bytes.left(payloadSize);
    const QByteArray checksum = QCryptographicHash::hash(payload, QCryptographicHash::Sha256);
    if (checksum.size() != checksumBytes ||
        std::memcmp(checksum.constData(), bytes.constData()+payloadSize,
                    std::size_t(checksumBytes)) != 0)
        invalidCheckpoint("Arc-length checkpoint checksum is invalid.");

    QDataStream stream(payload);
    configureStream(stream);
    quint32 magic = 0;
    quint32 version = 0;
    quint32 encodedCoordinateCount = 0;
    stream >> magic >> version >> encodedCoordinateCount;
    if (stream.status() != QDataStream::Ok || magic != checkpointMagic ||
        version != checkpointVersion || encodedCoordinateCount != coordinateCount)
        invalidCheckpoint("Arc-length checkpoint header is invalid or incompatible.");

    std::array<char, std::size_t(signatureBytes)> encodedSignature{};
    if (stream.readRawData(encodedSignature.data(), int(signatureBytes)) != signatureBytes ||
        stream.status() != QDataStream::Ok ||
        std::memcmp(encodedSignature.data(), signature.constData(),
                    std::size_t(signatureBytes)) != 0)
        invalidCheckpoint("Arc-length checkpoint belongs to a different model.");

    Point decoded;
    quint64 sequence = 0;
    stream >> sequence;
    decoded.sequence = std::uint64_t(sequence);
    decoded.coordinates.resize(coordinateCount);
    for (double &value : decoded.coordinates)
        stream >> value;
    decoded.tangent.resize(coordinateCount);
    for (double &value : decoded.tangent)
        stream >> value;
    decoded.previousCoordinates.resize(coordinateCount);
    for (double &value : decoded.previousCoordinates)
        stream >> value;
    decoded.previousTangent.resize(coordinateCount);
    for (double &value : decoded.previousTangent)
        stream >> value;
    stream >> decoded.arcLength >> decoded.lastIncrement >> decoded.equilibriumResidualN;
    quint32 correctionIterations = 0;
    stream >> correctionIterations;

    if (stream.status() != QDataStream::Ok || !stream.atEnd() ||
        correctionIterations > std::numeric_limits<unsigned>::max())
        invalidCheckpoint("Arc-length checkpoint payload is truncated or malformed.");
    decoded.correctionIterations = unsigned(correctionIterations);

    validateRestored(decoded);
    replace(std::move(decoded));
}
