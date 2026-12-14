// FMI 2.0 Co-Simulation transport. Each instance owns an isolated native PTS
// process; neither solver objects nor process-global property state cross ABI.
#include "fmi2Functions.h"
#include <nlohmann/json.hpp>
#include <windows.h>
#include <bcrypt.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <limits>
#include <memory>
#include <new>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {
using Json = nlohmann::json;
namespace fs = std::filesystem;

void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

struct Handle {
    HANDLE value{};
    Handle() = default;
    explicit Handle(HANDLE h) : value(h) {}
    ~Handle() { close(); }
    Handle(const Handle&) = delete;
    Handle& operator=(const Handle&) = delete;
    void close() noexcept {
        if (value && value != INVALID_HANDLE_VALUE) CloseHandle(value);
        value = nullptr;
    }
};

Json read_json(const fs::path& path) {
    std::ifstream input(path, std::ios::binary);
    require(input.good(), "Cannot open FMU resource file");
    return Json::parse(input);
}

fs::path resource_path(const char* location) {
    require(location != nullptr, "Missing FMU resource URI");
    std::string uri{location};
    if (uri.starts_with("file://localhost/")) uri.erase(0, 17);
    else if (uri.starts_with("file:///")) uri.erase(0, 8);
    else throw std::runtime_error("FMU resources require a local file:/// URI");
    std::string decoded;
    const auto hex = [](char c) -> int {
        if (c >= '0' && c <= '9') return c-'0';
        if (c >= 'A' && c <= 'F') return c-'A'+10;
        if (c >= 'a' && c <= 'f') return c-'a'+10;
        return -1;
    };
    for (std::size_t i=0; i<uri.size(); ++i) {
        if (uri[i] == '%') {
            require(i+2<uri.size() && hex(uri[i+1])>=0 && hex(uri[i+2])>=0, "Invalid resource URI escape");
            const char c = static_cast<char>(16*hex(uri[i+1])+hex(uri[i+2]));
            require(c != '\0', "NUL in resource URI");
            decoded += c;
            i += 2;
        } else {
            require(uri[i]!='?' && uri[i]!='#', "Resource URI must not contain query or fragment");
            decoded += uri[i];
        }
    }
    fs::path path{std::u8string(decoded.begin(), decoded.end())};
    require(path.is_absolute() && fs::is_directory(path), "FMU resources directory does not exist");
    return path;
}

// Never change the importing application's environment, current directory,
// DLL search path or global property configuration.
std::vector<wchar_t> child_environment(const fs::path& runtime) {
    const auto block = GetEnvironmentStringsW();
    require(block != nullptr, "Cannot read process environment");
    std::vector<std::wstring> entries;
    for (auto p=block; *p; p+=wcslen(p)+1) {
        const std::wstring item{p};
        if (_wcsnicmp(item.c_str(), L"PTS_COOLPROP_DLL=", 17) != 0 &&
            _wcsnicmp(item.c_str(), L"PTS_CO2_PROPERTY_PACKAGE=", 25) != 0 &&
            _wcsnicmp(item.c_str(), L"PATH=", 5) != 0) entries.push_back(item);
    }
    FreeEnvironmentStringsW(block);
    wchar_t system[MAX_PATH];
    const auto count=GetSystemDirectoryW(system, MAX_PATH);
    require(count>0 && count<MAX_PATH, "Cannot locate Windows system directory");
    entries.push_back(L"PATH="+std::wstring(system, count));
    if (fs::is_regular_file(runtime/L"CoolProp.dll")) entries.push_back(L"PTS_COOLPROP_DLL="+(runtime/L"CoolProp.dll").wstring());
    if (fs::is_regular_file(runtime/L"co2-certified.ptsprop")) entries.push_back(L"PTS_CO2_PROPERTY_PACKAGE="+(runtime/L"co2-certified.ptsprop").wstring());
    std::sort(entries.begin(), entries.end(), [](const auto& a, const auto& b) { return _wcsicmp(a.c_str(), b.c_str())<0; });
    std::vector<wchar_t> result;
    for (const auto& entry : entries) { result.insert(result.end(), entry.begin(), entry.end()); result.push_back(0); }
    result.push_back(0);
    return result;
}

class Process {
    Handle process_, job_, input_, output_;
    std::string buffered_;
    std::uint64_t request_id_{};
    double timeout_s_{};
public:
    Process(const fs::path& runtime, double timeout_s) : timeout_s_(timeout_s) {
        SECURITY_ATTRIBUTES security{sizeof(SECURITY_ATTRIBUTES), nullptr, TRUE};
        Handle child_input, child_output;
        require(CreatePipe(&child_input.value, &input_.value, &security, 1024*1024) != 0, "Cannot create input pipe");
        // An overlapped local pipe wakes on data, not Sleep(1), which Windows
        // may round to a ~15.6 ms scheduler tick. No global timer changes.
        // Different extracted FMUs can load separate copies of this DLL in
        // one importer. A DLL-local counter alone is therefore not unique.
        std::array<unsigned char, 16> random{};
        require(BCryptGenRandom(nullptr, random.data(), static_cast<ULONG>(random.size()), BCRYPT_USE_SYSTEM_PREFERRED_RNG)==0,
                "Cannot create unique pipe identity");
        std::wstring nonce;
        for (const auto value : random) { nonce += L"0123456789abcdef"[value>>4]; nonce += L"0123456789abcdef"[value&15]; }
        const auto pipe_name=L"\\\\.\\pipe\\pts-fmu-"+std::to_wstring(GetCurrentProcessId())+L"-"+nonce;
        output_.value=CreateNamedPipeW(pipe_name.c_str(), PIPE_ACCESS_INBOUND|FILE_FLAG_OVERLAPPED|FILE_FLAG_FIRST_PIPE_INSTANCE,
            PIPE_TYPE_BYTE|PIPE_READMODE_BYTE|PIPE_WAIT|PIPE_REJECT_REMOTE_CLIENTS, 1, 1024*1024, 1024*1024, 0, nullptr);
        require(output_.value!=INVALID_HANDLE_VALUE, "Cannot create output pipe");
        Handle connected{CreateEventW(nullptr, TRUE, FALSE, nullptr)};
        require(connected.value, "Cannot create pipe connection event");
        OVERLAPPED connection{};
        connection.hEvent=connected.value;
        const bool pending=!ConnectNamedPipe(output_.value, &connection);
        require(!pending || GetLastError()==ERROR_IO_PENDING, "Cannot await pipe connection");
        child_output.value=CreateFileW(pipe_name.c_str(), GENERIC_WRITE, 0, &security, OPEN_EXISTING, 0, nullptr);
        if (child_output.value==INVALID_HANDLE_VALUE) {
            CancelIoEx(output_.value, &connection);
            DWORD ignored{}; GetOverlappedResult(output_.value, &connection, &ignored, TRUE);
            throw std::runtime_error("Cannot open child output pipe");
        }
        DWORD ignored{};
        require(!pending || GetOverlappedResult(output_.value, &connection, &ignored, TRUE), "Cannot complete pipe connection");
        require(SetHandleInformation(input_.value, HANDLE_FLAG_INHERIT, 0) != 0 &&
                SetHandleInformation(output_.value, HANDLE_FLAG_INHERIT, 0) != 0, "Cannot protect pipe handles");
        Handle errors{CreateFileW(L"NUL", GENERIC_WRITE, FILE_SHARE_READ|FILE_SHARE_WRITE, &security, OPEN_EXISTING, 0, nullptr)};
        require(errors.value != INVALID_HANDLE_VALUE, "Cannot create child error sink");
        job_.value = CreateJobObjectW(nullptr, nullptr);
        JOBOBJECT_EXTENDED_LIMIT_INFORMATION limits{};
        limits.BasicLimitInformation.LimitFlags = JOB_OBJECT_LIMIT_KILL_ON_JOB_CLOSE;
        require(job_.value && SetInformationJobObject(job_.value, JobObjectExtendedLimitInformation, &limits, sizeof(limits)), "Cannot isolate FMU child process");
        SIZE_T size{};
        InitializeProcThreadAttributeList(nullptr, 1, 0, &size);
        std::vector<unsigned char> storage(size);
        auto attributes = reinterpret_cast<LPPROC_THREAD_ATTRIBUTE_LIST>(storage.data());
        require(InitializeProcThreadAttributeList(attributes, 1, 0, &size) != 0, "Cannot initialize process handle list");
        HANDLE handles[]{child_input.value, child_output.value, errors.value};
        if (!UpdateProcThreadAttribute(attributes, 0, PROC_THREAD_ATTRIBUTE_HANDLE_LIST, handles, sizeof(handles), nullptr, nullptr)) {
            DeleteProcThreadAttributeList(attributes);
            throw std::runtime_error("Cannot restrict inherited process handles");
        }
        STARTUPINFOEXW startup{};
        startup.StartupInfo.cb = sizeof(startup);
        startup.StartupInfo.dwFlags = STARTF_USESTDHANDLES;
        startup.StartupInfo.hStdInput = child_input.value;
        startup.StartupInfo.hStdOutput = child_output.value;
        startup.StartupInfo.hStdError = errors.value;
        startup.lpAttributeList = attributes;
        const auto executable = runtime/L"pts-signal-module.exe";
        auto command = L"\""+executable.wstring()+L"\" --config module.json";
        auto environment = child_environment(runtime);
        PROCESS_INFORMATION info{};
        const bool created = CreateProcessW(executable.c_str(), command.data(), nullptr, nullptr, TRUE,
            CREATE_NO_WINDOW|CREATE_SUSPENDED|CREATE_UNICODE_ENVIRONMENT|EXTENDED_STARTUPINFO_PRESENT,
            environment.data(), runtime.c_str(), &startup.StartupInfo, &info) != 0;
        DeleteProcThreadAttributeList(attributes);
        require(created, "Cannot launch packaged pts-signal-module.exe");
        process_.value = info.hProcess;
        Handle thread{info.hThread};
        if (!AssignProcessToJobObject(job_.value, process_.value)) {
            TerminateProcess(process_.value, 2);
            throw std::runtime_error("Cannot assign FMU process to cleanup job");
        }
        require(ResumeThread(thread.value) != static_cast<DWORD>(-1), "Cannot resume FMU child process");
    }
    ~Process() {
        input_.close(); // EOF is a graceful shutdown request to the signal host.
        if (process_.value && WaitForSingleObject(process_.value, 2000) == WAIT_TIMEOUT) TerminateJobObject(job_.value, 2);
    }
    Json receive() {
        const auto start = std::chrono::steady_clock::now();
        for (;;) {
            if (const auto end=buffered_.find('\n'); end!=std::string::npos) {
                const auto line = buffered_.substr(0, end);
                buffered_.erase(0, end+1);
                return Json::parse(line);
            }
            const double remaining=timeout_s_-std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
            require(remaining>0, "PTS process response timeout");
            Handle received{CreateEventW(nullptr, TRUE, FALSE, nullptr)};
            require(received.value, "Cannot create response event");
            OVERLAPPED operation{};
            operation.hEvent=received.value;
            char buffer[16384];
            DWORD count{};
            if (!ReadFile(output_.value, buffer, sizeof(buffer), &count, &operation)) {
                require(GetLastError()==ERROR_IO_PENDING, "PTS process disconnected");
                const auto wait_ms=static_cast<DWORD>(std::min(remaining*1000+1, static_cast<double>(INFINITE-1)));
                if (WaitForSingleObject(received.value, wait_ms)!=WAIT_OBJECT_0) {
                    CancelIoEx(output_.value, &operation);
                    GetOverlappedResult(output_.value, &operation, &count, TRUE);
                    throw std::runtime_error("PTS process response timeout");
                }
                require(GetOverlappedResult(output_.value, &operation, &count, FALSE)!=0, "Cannot read PTS process response");
            }
            require(count>0, "PTS process disconnected");
            buffered_.append(buffer, count);
            require(buffered_.size() <= 8*1024*1024, "PTS response exceeds 8 MiB");
        }
    }
    Json request(Json value) {
        const auto id = ++request_id_;
        value["request_id"] = id;
        const auto line = value.dump()+"\n";
        require(line.size() <= 65536, "FMU request exceeds 64 KiB");
        DWORD count{};
        require(WriteFile(input_.value, line.data(), static_cast<DWORD>(line.size()), &count, nullptr) && count==line.size(), "Cannot send PTS request");
        const auto reply = receive();
        require(reply.at("request_id").get<std::uint64_t>()==id, "PTS response sequence mismatch");
        if (!reply.value("ok", false)) throw std::runtime_error(reply.value("error", "PTS request rejected"));
        return reply.value("result", Json{});
    }
};

enum class State { instantiated, initialization, stepping, terminated, error };
struct Instance {
    fmi2CallbackFunctions callbacks;
    std::string name;
    fs::path resources;
    Json definition;
    Json frame;
    std::vector<double> values;
    std::unique_ptr<Process> process;
    State state{State::instantiated};
    bool logging{};
    bool inputs_dirty{};
    bool setup{};
    bool stop_defined{};
    double start_time{}, last_time{}, initial_module_time{}, stop_time{};
    std::uint64_t sequence{};
    fmi2Status step_status{fmi2OK};

    Instance(fmi2CallbackFunctions f, std::string n, fs::path r, Json d, bool l)
        : callbacks(f), name(std::move(n)), resources(std::move(r)), definition(std::move(d)), logging(l) { reset_values(); }
    void log(fmi2Status status, const char* message) const noexcept {
        if (callbacks.logger && (logging || status>=fmi2Warning))
            callbacks.logger(callbacks.componentEnvironment, name.c_str(), status, "logStatusError", "%s", message);
    }
    void reset_values() {
        values.clear();
        for (const auto& variable : definition.at("variables")) values.push_back(variable.at("start").get<double>());
    }
    void publish(const Json& next) {
        auto staged = values;
        for (std::size_t i=0; i<staged.size(); ++i) {
            const auto& variable = definition.at("variables")[i];
            if (variable.at("causality")=="output") staged[i]=next.at("values").at(variable.at("id").get<std::string>()).get<double>();
            require(std::isfinite(staged[i]), "Non-finite FMU output");
        }
        frame=next;
        values.swap(staged);
    }
};

template<class Function> fmi2Status call(fmi2Component component, Function&& function) noexcept {
    if (!component) return fmi2Error;
    auto& instance = *static_cast<Instance*>(component);
    try { return function(instance); }
    catch (const std::exception& error) { instance.log(fmi2Error, error.what()); }
    catch (...) { instance.log(fmi2Error, "Unhandled FMI adapter error"); }
    instance.state=State::error;
    instance.step_status=fmi2Error;
    instance.process.reset(); // No hidden background work after an FMI error.
    return fmi2Error;
}

bool close_time(double a, double b) {
    return std::isfinite(a) && std::isfinite(b) && std::abs(a-b)<=32*std::numeric_limits<double>::epsilon()*std::max({1.,std::abs(a),std::abs(b)});
}
fmi2Status unsupported(fmi2Component c) { return call(c, [](Instance&) -> fmi2Status { throw std::runtime_error("Unsupported FMI capability; consult modelDescription.xml"); }); }
} // namespace

extern "C" {
const char* fmi2GetVersion() { return "2.0"; }
const char* fmi2GetTypesPlatform() { return fmi2TypesPlatform; }
fmi2Component fmi2Instantiate(fmi2String name, fmi2Type type, fmi2String guid, fmi2String location,
                            const fmi2CallbackFunctions* callbacks, fmi2Boolean, fmi2Boolean logging) {
    if (!callbacks || !callbacks->allocateMemory || !callbacks->freeMemory || !name || !*name) return nullptr;
    void* memory{};
    try {
        require(type==fmi2CoSimulation, "Only FMI 2.0 Co-Simulation is supported");
        const auto resources = resource_path(location);
        auto definition = read_json(resources/L"fmi2.json");
        require(guid && definition.at("guid")==guid, "FMU GUID does not match packaged resources");
        memory=callbacks->allocateMemory(1, sizeof(Instance));
        require(memory != nullptr, "Cannot allocate FMU instance");
        return new(memory) Instance{*callbacks, name, resources, std::move(definition), logging!=0};
    } catch (const std::exception& error) {
        if (callbacks->logger) callbacks->logger(callbacks->componentEnvironment, name, fmi2Error, "logStatusError", "%s", error.what());
    } catch (...) {}
    if (memory) callbacks->freeMemory(memory);
    return nullptr;
}
void fmi2FreeInstance(fmi2Component c) {
    if (!c) return;
    auto instance=static_cast<Instance*>(c);
    const auto free_memory=instance->callbacks.freeMemory;
    instance->~Instance();
    free_memory(instance);
}
fmi2Status fmi2SetDebugLogging(fmi2Component c, fmi2Boolean on, size_t count, const fmi2String categories[]) {
    return call(c, [&](Instance& p) { require(!count || categories, "Null log categories"); p.logging=on!=0; return fmi2OK; });
}
fmi2Status fmi2SetupExperiment(fmi2Component c, fmi2Boolean tolerance_defined, fmi2Real tolerance,
                              fmi2Real start, fmi2Boolean stop_defined, fmi2Real stop) {
    return call(c, [&](Instance& p) {
        require(p.state==State::instantiated, "setupExperiment requires instantiated state");
        require(std::isfinite(start) && (!tolerance_defined || (std::isfinite(tolerance) && tolerance>0)), "Invalid experiment time or tolerance");
        const bool bounded=!p.definition.at("duration_s").is_null();
        const double end=bounded?start+p.definition.at("duration_s").get<double>():0.0;
        require(!bounded || std::isfinite(end), "Experiment time range is not representable");
        require(!stop_defined || (std::isfinite(stop) && stop>start), "Invalid experiment stop time");
        require(!bounded || !stop_defined || stop<=end || close_time(stop,end), "Experiment stop exceeds packaged scenario duration");
        p.stop_defined=stop_defined || bounded;
        p.stop_time=stop_defined?stop:end;
        if (p.stop_defined) {
            const double intervals=(p.stop_time-start)/p.definition.at("step_size_s").get<double>();
            require(std::isfinite(intervals) && std::abs(intervals-std::round(intervals))<1e-9, "Experiment stop must lie on the fixed communication grid");
        }
        p.start_time=p.last_time=start; p.setup=true;
        return fmi2OK; // Internal solver tolerances remain those in solver.yaml.
    });
}
fmi2Status fmi2EnterInitializationMode(fmi2Component c) {
    return call(c, [](Instance& p) {
        require(p.state==State::instantiated, "enterInitializationMode requires instantiated state");
        if (!p.setup) {
            p.start_time=p.last_time=0;
            p.stop_defined=!p.definition.at("duration_s").is_null();
            p.stop_time=p.stop_defined?p.definition.at("duration_s").get<double>():0.0;
        }
        p.process=std::make_unique<Process>(p.resources/L"runtime", p.definition.at("response_timeout_s"));
        const auto ready=p.process->receive();
        if (ready.value("event", "")!="ready") throw std::runtime_error(ready.value("error", "PTS initialization failed"));
        require(ready.at("catalog").at("time_role")=="slave", "FMU must be externally clocked");
        require(close_time(ready.at("catalog").at("communication_step_s"), p.definition.at("step_size_s")), "Packaged communication step mismatch");
        require(ready.at("catalog").value("run_until_stopped",false)==p.definition.at("duration_s").is_null(), "Packaged execution horizon mismatch");
        p.initial_module_time=ready.at("frame").at("simulation_time_s");
        p.sequence=ready.at("frame").at("received_input_sequence");
        p.publish(ready.at("frame"));
        p.state=State::initialization;
        return fmi2OK;
    });
}
fmi2Status fmi2ExitInitializationMode(fmi2Component c) {
    return call(c, [](Instance& p) { require(p.state==State::initialization, "exitInitializationMode requires initialization state"); p.state=State::stepping; return fmi2OK; });
}
fmi2Status fmi2Terminate(fmi2Component c) {
    return call(c, [](Instance& p) { require(p.state==State::stepping, "terminate requires initialized state"); p.process.reset(); p.state=State::terminated; return fmi2OK; });
}
fmi2Status fmi2Reset(fmi2Component c) {
    return call(c, [](Instance& p) {
        p.process.reset(); p.frame=nullptr; p.reset_values(); p.setup=false;
        p.start_time=p.last_time=p.initial_module_time=p.stop_time=0; p.sequence=0;
        p.stop_defined=false; p.inputs_dirty=false; p.step_status=fmi2OK; p.state=State::instantiated; return fmi2OK;
    });
}
fmi2Status fmi2SetReal(fmi2Component c, const fmi2ValueReference vr[], size_t n, const fmi2Real values[]) {
    return call(c, [&](Instance& p) {
        require(p.state==State::instantiated || p.state==State::initialization || p.state==State::stepping, "setReal invalid state");
        require(!n || (vr && values), "Null setReal array");
        auto staged=p.values;
        for (size_t i=0; i<n; ++i) {
            require(vr[i]<p.values.size(), "Unknown value reference");
            const auto& variable=p.definition.at("variables")[vr[i]];
            require(variable.at("causality")=="input", "Cannot write an FMU output");
            const auto value=values[i];
            require(std::isfinite(value) && value>=variable.at("minimum").get<double>() && value<=variable.at("maximum").get<double>(), "FMU input outside declared range");
            if (variable.contains("allowed_values")) require(std::ranges::any_of(variable.at("allowed_values"), [&](const auto& option) { return option.at("value").template get<double>()==value; }), "Invalid discrete command value");
            staged[vr[i]]=value;
        }
        p.inputs_dirty=p.inputs_dirty || staged!=p.values;
        p.values.swap(staged);
        return fmi2OK;
    });
}
fmi2Status fmi2GetReal(fmi2Component c, const fmi2ValueReference vr[], size_t n, fmi2Real values[]) {
    return call(c, [&](Instance& p) {
        require(!n || (vr && values), "Null getReal array");
        for (size_t i=0; i<n; ++i) {
            require(vr[i]<p.values.size(), "Unknown value reference");
            require(p.state!=State::instantiated || p.definition.at("variables")[vr[i]].at("causality")=="input", "Output requires initialization");
        }
        for (size_t i=0; i<n; ++i) values[i]=p.values[vr[i]];
        return fmi2OK;
    });
}
fmi2Status fmi2DoStep(fmi2Component c, fmi2Real current, fmi2Real step, fmi2Boolean) {
    return call(c, [&](Instance& p) {
        require(p.state==State::stepping, "doStep requires initialized, non-failed state");
        // Permit floating-point accumulation in the importer's clock, but
        // never anywhere near a whole (or meaningful fraction of a) step.
        const double clock_epsilon=std::max(1e-12, std::min(p.definition.at("step_size_s").get<double>()*1e-4,
            1e-9*std::max({1.,std::abs(current),std::abs(p.last_time)})));
        const auto same_clock=[&](double a, double b) { return std::isfinite(a) && std::isfinite(b) && std::abs(a-b)<=clock_epsilon; };
        require(same_clock(current,p.last_time), "Stale or mismatched communication point");
        require(close_time(step,p.definition.at("step_size_s")), "Only the declared fixed communication step is supported");
        require(std::isfinite(current+step) && current+step>current, "Communication clock is not representable");
        require(!p.stop_defined || current+step<=p.stop_time || close_time(current+step,p.stop_time), "Step exceeds experiment stop time");
        require(p.frame.at("status")!="completed", "Packaged scenario has ended");
        Json inputs=Json::object();
        for (std::size_t i=0; i<p.values.size(); ++i) if (p.definition.at("variables")[i].at("causality")=="input") inputs[p.definition.at("variables")[i].at("id").get<std::string>()]=p.values[i];
        const auto cycle=p.frame.at("cycle");
        if (p.inputs_dirty && !inputs.empty()) {
            require(p.sequence<std::numeric_limits<std::uint64_t>::max(), "Input sequence exhausted");
            static_cast<void>(p.process->request({{"op","set_inputs"},{"values",inputs},{"sequence",++p.sequence},{"expected_cycle",cycle}}));
        }
        const auto next=p.process->request({{"op","step"},{"expected_cycle",cycle}});
        if (next.at("status")=="failed") throw std::runtime_error(next.value("error", "PTS communication interval failed and rolled back"));
        const double next_time=p.start_time+next.at("simulation_time_s").get<double>()-p.initial_module_time;
        require(same_clock(next_time,current+step), "PTS did not reach the requested communication point");
        p.publish(next); p.last_time=next_time; p.inputs_dirty=false; p.step_status=fmi2OK;
        return fmi2OK;
    });
}
fmi2Status fmi2GetStatus(fmi2Component c, fmi2StatusKind kind, fmi2Status* value) {
    return call(c, [&](Instance& p) { require(value, "Null status result"); if (kind!=fmi2DoStepStatus) return fmi2Discard; *value=p.step_status; return fmi2OK; });
}
fmi2Status fmi2GetRealStatus(fmi2Component c, fmi2StatusKind kind, fmi2Real* value) {
    return call(c, [&](Instance& p) { require(value, "Null status result"); if (kind!=fmi2LastSuccessfulTime) return fmi2Discard; *value=p.last_time; return fmi2OK; });
}
fmi2Status fmi2GetBooleanStatus(fmi2Component c, fmi2StatusKind kind, fmi2Boolean* value) {
    return call(c, [&](Instance& p) { require(value, "Null status result"); if (kind!=fmi2Terminated) return fmi2Discard; *value=p.state==State::terminated || p.state==State::error || (!p.frame.is_null() && p.frame.value("status", "")=="completed"); return fmi2OK; });
}
fmi2Status fmi2GetIntegerStatus(fmi2Component, fmi2StatusKind, fmi2Integer*) { return fmi2Discard; }
fmi2Status fmi2GetStringStatus(fmi2Component, fmi2StatusKind, fmi2String*) { return fmi2Discard; }
fmi2Status fmi2GetInteger(fmi2Component c, const fmi2ValueReference[], size_t n, fmi2Integer[]) { return n?unsupported(c):fmi2OK; }
fmi2Status fmi2GetBoolean(fmi2Component c, const fmi2ValueReference[], size_t n, fmi2Boolean[]) { return n?unsupported(c):fmi2OK; }
fmi2Status fmi2GetString(fmi2Component c, const fmi2ValueReference[], size_t n, fmi2String[]) { return n?unsupported(c):fmi2OK; }
fmi2Status fmi2SetInteger(fmi2Component c, const fmi2ValueReference[], size_t n, const fmi2Integer[]) { return n?unsupported(c):fmi2OK; }
fmi2Status fmi2SetBoolean(fmi2Component c, const fmi2ValueReference[], size_t n, const fmi2Boolean[]) { return n?unsupported(c):fmi2OK; }
fmi2Status fmi2SetString(fmi2Component c, const fmi2ValueReference[], size_t n, const fmi2String[]) { return n?unsupported(c):fmi2OK; }
fmi2Status fmi2GetFMUstate(fmi2Component c, fmi2FMUstate*) { return unsupported(c); }
fmi2Status fmi2SetFMUstate(fmi2Component c, fmi2FMUstate) { return unsupported(c); }
fmi2Status fmi2FreeFMUstate(fmi2Component c, fmi2FMUstate*) { return unsupported(c); }
fmi2Status fmi2SerializedFMUstateSize(fmi2Component c, fmi2FMUstate, size_t*) { return unsupported(c); }
fmi2Status fmi2SerializeFMUstate(fmi2Component c, fmi2FMUstate, fmi2Byte[], size_t) { return unsupported(c); }
fmi2Status fmi2DeSerializeFMUstate(fmi2Component c, const fmi2Byte[], size_t, fmi2FMUstate*) { return unsupported(c); }
fmi2Status fmi2GetDirectionalDerivative(fmi2Component c, const fmi2ValueReference[], size_t, const fmi2ValueReference[], size_t, const fmi2Real[], fmi2Real[]) { return unsupported(c); }
fmi2Status fmi2SetRealInputDerivatives(fmi2Component c, const fmi2ValueReference[], size_t, const fmi2Integer[], const fmi2Real[]) { return unsupported(c); }
fmi2Status fmi2GetRealOutputDerivatives(fmi2Component c, const fmi2ValueReference[], size_t, const fmi2Integer[], fmi2Real[]) { return unsupported(c); }
fmi2Status fmi2CancelStep(fmi2Component c) { return unsupported(c); }
} // extern C
