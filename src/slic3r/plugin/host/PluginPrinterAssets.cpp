#include "PluginPrinterAssets.hpp"

#include "libslic3r/Config.hpp"
#include "libslic3r/PrintConfig.hpp"
#include "libslic3r/PrinterAssetRef.hpp"
#include "slic3r/plugin/PluginDescriptor.hpp"
#include "slic3r/plugin/PluginFsUtils.hpp"
#include "slic3r/plugin/PluginManager.hpp"
#include "slic3r/plugin/PythonPluginInterface.hpp"
#include "slic3r/plugin/pluginTypes/resourcePrinterAsset/ResourcePrinterAssetPluginCapability.hpp"

#include <boost/algorithm/string/case_conv.hpp>
#include <boost/algorithm/string/predicate.hpp>
#include <boost/filesystem/path.hpp>
#include <boost/log/trivial.hpp>

#include <algorithm>
#include <exception>
#include <map>
#include <memory>
#include <mutex>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace Slic3r {

PluginPrinterAssets &PluginPrinterAssets::instance()
{
    static PluginPrinterAssets registry;
    return registry;
}

std::optional<PrinterAssetPackEntry> PluginPrinterAssets::build_entry(const PluginCapabilityId &id) const
{
    // Query by id and re-check state; the manager copies the shared_ptr and releases its lock.
    auto capability = PluginManager::instance().get_plugin_capability(id, /*only_enabled=*/false);
    if (!capability || !capability->is_enabled() || capability->type() != PluginCapabilityType::ResourcePrinterAsset)
        return std::nullopt;

    auto asset_capability = std::dynamic_pointer_cast<ResourcePrinterAssetPluginCapability>(capability);
    if (!asset_capability)
        return std::nullopt;

    // An empty directory means resolution failed at load, so the pack contributes nothing.
    const std::string &asset_dir = asset_capability->asset_dir();
    if (asset_dir.empty())
        return std::nullopt;

    PluginDescriptor descriptor;
    if (!PluginManager::instance().try_get_plugin_descriptor_for_capability(capability->name(), PluginCapabilityType::ResourcePrinterAsset,
                                                                            descriptor))
        return std::nullopt;

    PrinterAssetPackEntry entry;
    entry.id           = capability->identity();
    entry.plugin_key   = entry.id.plugin_key;
    entry.display_name = capability->name();
    entry.asset_dir    = asset_dir;
    entry.plugin_root  = descriptor.plugin_root;
    // References name cloud packs by their uuid, the same on every machine. Packs installed by hand
    // fall back to their plugin key, which only this machine knows.
    entry.pack_id = descriptor.cloud_uuid().empty() ? descriptor.plugin_key : boost::algorithm::to_lower_copy(descriptor.cloud_uuid());

    std::string error;
    entry.files = collect_printer_asset_files(asset_dir, entry.plugin_root, error);
    if (!error.empty())
        return std::nullopt;
    return entry;
}

bool PluginPrinterAssets::on_plugin_register(const std::string &plugin_key)
{
    bool changed = false;
    for (const auto &capability : PluginManager::instance().get_plugin_capabilities(plugin_key, PluginCapabilityType::ResourcePrinterAsset)) {
        if (capability && on_cap_register(capability->identity()))
            changed = true;
    }
    return changed;
}

bool PluginPrinterAssets::on_plugin_deregister(const std::string &plugin_key)
{
    std::lock_guard<std::mutex> lock(m_mutex);
    bool changed = false;
    for (auto it = m_entries.begin(); it != m_entries.end();) {
        if (it->first.plugin_key == plugin_key) {
            it      = m_entries.erase(it);
            changed = true;
        } else {
            ++it;
        }
    }
    return changed;
}

bool PluginPrinterAssets::on_cap_register(const PluginCapabilityId &id)
{
    std::optional<PrinterAssetPackEntry> entry = build_entry(id);

    std::lock_guard<std::mutex> lock(m_mutex);
    if (!entry)
        return m_entries.erase(id) > 0;
    // A re-enable rebuilds the same entry; the bed only redraws when something it shows changed.
    auto existing = m_entries.find(entry->id);
    const bool changed = existing == m_entries.end() || existing->second.pack_id != entry->pack_id ||
                         existing->second.display_name != entry->display_name ||
                         existing->second.asset_dir != entry->asset_dir || existing->second.files != entry->files;
    m_entries[entry->id] = std::move(*entry);
    return changed;
}

bool PluginPrinterAssets::on_cap_deregister(const PluginCapabilityId &id)
{
    std::lock_guard<std::mutex> lock(m_mutex);
    return m_entries.erase(id) > 0;
}

void PluginPrinterAssets::initial_sweep()
{
    std::map<PluginCapabilityId, PrinterAssetPackEntry> entries;
    for (const auto &capability : PluginManager::instance().get_plugin_capabilities("", PluginCapabilityType::ResourcePrinterAsset)) {
        if (!capability)
            continue;
        // This runs from GUI_App::on_init, outside the loader's and the manager's guards: a throw here
        // would abort startup, so a fault only costs the pack its files.
        try {
            std::optional<PrinterAssetPackEntry> entry = build_entry(capability->identity());
            if (entry)
                entries[entry->id] = std::move(*entry);
        } catch (const std::exception &ex) {
            BOOST_LOG_TRIVIAL(warning) << "Printer asset pack '" << capability->identity().plugin_key << "/"
                                       << capability->identity().name << "' could not be listed: " << ex.what();
        } catch (...) {
            BOOST_LOG_TRIVIAL(warning) << "Printer asset pack of plugin '" << capability->identity().plugin_key
                                       << "' could not be listed";
        }
    }

    std::lock_guard<std::mutex> lock(m_mutex);
    m_entries = std::move(entries);
}

std::vector<PrinterAssetPackEntry> PluginPrinterAssets::entries() const
{
    std::lock_guard<std::mutex> lock(m_mutex);

    std::vector<PrinterAssetPackEntry> result;
    result.reserve(m_entries.size());
    for (const auto &entry : m_entries)
        result.push_back(entry.second);
    return result;
}

// The file of `entry` that `ref` names, or empty when `entry` is another pack or lacks the file. `pack_id` is
// the reference's plugin id in lower case. Matched against the validated listing by name, so a reference can
// never leave the pack.
static std::string pack_file(const PrinterAssetPackEntry &entry, const std::string &pack_id, const PrinterAssetRef &ref)
{
    if (entry.pack_id != pack_id && entry.plugin_key != ref.plugin_id)
        return {};
    for (const std::string &file : entry.files)
        if (boost::filesystem::path(file).filename().string() == ref.filename)
            return file;
    return {};
}

std::string PluginPrinterAssets::resolve(const PrinterAssetRef &ref) const
{
    const std::string pack_id = boost::algorithm::to_lower_copy(ref.plugin_id);

    std::lock_guard<std::mutex> lock(m_mutex);
    for (const auto &[id, entry] : m_entries)
        if (std::string file = pack_file(entry, pack_id, ref); !file.empty())
            return file;
    return {};
}

std::string PluginPrinterAssets::capability_name(const PrinterAssetRef &ref) const
{
    const std::string pack_id = boost::algorithm::to_lower_copy(ref.plugin_id);

    std::lock_guard<std::mutex> lock(m_mutex);
    for (const auto &[id, entry] : m_entries)
        if (!pack_file(entry, pack_id, ref).empty())
            return entry.display_name;
    return {};
}

std::string resolve_printer_asset_value(const std::string &value)
{
    const std::optional<PrinterAssetRef> ref = parse_printer_asset_ref(value);
    return ref ? PluginPrinterAssets::instance().resolve(*ref) : value;
}

// The installed plugin `ref` names (a cloud pack by uuid, a pack installed by hand by plugin key)
// and its only printer-asset capability; enabled or not, since a disabled pack is still installed.
// Returns false when the plugin is not installed here or provides none, or several (which the
// reference alone cannot tell apart).
static bool installed_pack_identity(const PrinterAssetRef &ref, PluginDescriptor &descriptor, std::string &capability_name)
{
    const auto matches = [&ref](const PluginDescriptor &candidate) {
        return candidate.is_cloud_plugin() ? boost::algorithm::iequals(candidate.cloud_uuid(), ref.plugin_id)
                                           : candidate.plugin_key == ref.plugin_id;
    };

    std::vector<std::pair<std::string, std::string>> found; // plugin key, capability name
    for (const auto &capability : PluginManager::instance().get_plugin_capabilities("", PluginCapabilityType::ResourcePrinterAsset,
                                                                                     /*only_enabled=*/false)) {
        if (!capability)
            continue;
        PluginDescriptor candidate;
        if (!PluginManager::instance().try_get_plugin_descriptor(capability->identity().plugin_key, candidate) || !matches(candidate))
            continue;
        found.emplace_back(capability->identity().plugin_key, capability->name());
    }
    if (found.size() != 1 || !PluginManager::instance().try_get_plugin_descriptor(found.front().first, descriptor))
        return false;
    capability_name = found.front().second;
    return true;
}

// The name of the ResourcePrinterAsset capability an installed plugin provides for `ref`, enabled or
// not, or empty when the plugin is not installed here or provides none (or several).
static std::string installed_capability_name(const PrinterAssetRef &ref)
{
    PluginDescriptor descriptor;
    std::string      capability_name;
    return installed_pack_identity(ref, descriptor, capability_name) ? std::move(capability_name) : std::string();
}

// The exact "name;uuid;capability" reference the resolver would produce for the pack a selected bed
// file names, built from the installed plugin's own descriptor: a cloud pack keeps its display name
// and uuid, a pack installed by hand its plugin key with an empty uuid. Seeding it before the
// manifest rebuild keeps a newly selected pack's identity even when the preset's manifest does not
// name it yet (or names it with a stale capability). Empty when the plugin is not installed here or
// its capability cannot be told apart.
static std::string installed_pack_ref(const PrinterAssetRef &ref)
{
    // A loaded pack's registry entry knows which of its capabilities the file belongs to.
    const std::string pack_id = boost::algorithm::to_lower_copy(ref.plugin_id);
    for (const PrinterAssetPackEntry &entry : PluginPrinterAssets::instance().entries())
        if (!pack_file(entry, pack_id, ref).empty()) {
            PluginDescriptor descriptor;
            if (PluginManager::instance().try_get_plugin_descriptor(entry.plugin_key, descriptor))
                return (descriptor.is_cloud_plugin() ? descriptor.name : descriptor.plugin_key) + ';' + descriptor.cloud_uuid() + ';' +
                       entry.display_name;
        }

    PluginDescriptor descriptor;
    std::string      capability_name;
    if (!installed_pack_identity(ref, descriptor, capability_name))
        return {};
    return (descriptor.is_cloud_plugin() ? descriptor.name : descriptor.plugin_key) + ';' + descriptor.cloud_uuid() + ';' +
           capability_name;
}

// True when `entry` names the pack `ref` names: a cloud pack by its uuid (case-insensitively), a pack
// installed by hand by its plugin key (exactly). Entries carry no type, so this exact identity is
// what keeps two packs of the same capability name apart.
static bool manifest_entry_names_pack(const PluginCapabilityRef &entry, const PrinterAssetRef &ref)
{
    return entry.uuid.empty() ? entry.name == ref.plugin_id : boost::algorithm::iequals(entry.uuid, ref.plugin_id);
}

// The capability name a manifest entry holds for the pack `ref` names, matched by uuid for a cloud
// pack and by plugin key (the first field) for a local one. Entries carry no type, so a name the
// config already lists as an asset pack wins over another capability of the same plugin.
static std::string manifest_capability_name(const std::vector<const ConfigOptionStrings *> &manifests, const PrinterAssetRef &ref,
                                            const std::vector<std::string> &known_names)
{
    std::string first_match;
    for (const ConfigOptionStrings *manifest : manifests) {
        if (manifest == nullptr)
            continue;
        for (const std::string &entry : manifest->values) {
            const std::optional<PluginCapabilityRef> parsed = parse_capability_ref(entry);
            if (!parsed || !manifest_entry_names_pack(*parsed, ref))
                continue;
            if (std::find(known_names.begin(), known_names.end(), parsed->capability_name) != known_names.end())
                return parsed->capability_name;
            if (first_match.empty())
                first_match = parsed->capability_name;
        }
    }
    return first_match;
}

// Appends the manifest entries that name `ref`'s pack exactly: a cloud pack by its uuid (case
// insensitively), a pack installed by hand by its plugin key (exactly). Among a pack's entries those
// whose capability name the config already lists as an asset pack win, so a plugin's other capability
// of the same id cannot be seeded for it; without one the first entry is used. The manifest entries
// carry no type, so this exact identity is what keeps two packs of the same capability name apart.
static void seed_exact_manifest_refs(const std::vector<const ConfigOptionStrings *> &manifests, const PrinterAssetRef &ref,
                                     const std::vector<std::string> &known_names, std::vector<std::string> &seeds)
{
    std::vector<std::string> named;
    std::string              first_match;
    for (const ConfigOptionStrings *manifest : manifests) {
        if (manifest == nullptr)
            continue;
        for (const std::string &entry : manifest->values) {
            const std::optional<PluginCapabilityRef> parsed = parse_capability_ref(entry);
            if (!parsed)
                continue;
            const bool names_pack = parsed->uuid.empty() ? parsed->name == ref.plugin_id
                                                         : boost::algorithm::iequals(parsed->uuid, ref.plugin_id);
            if (!names_pack)
                continue;
            if (std::find(known_names.begin(), known_names.end(), parsed->capability_name) != known_names.end()) {
                if (std::find(named.begin(), named.end(), entry) == named.end())
                    named.push_back(entry);
            } else if (first_match.empty()) {
                first_match = entry;
            }
        }
    }
    if (named.empty() && !first_match.empty())
        named.push_back(std::move(first_match));
    for (std::string &entry : named)
        if (std::find(seeds.begin(), seeds.end(), entry) == seeds.end())
            seeds.push_back(std::move(entry));
}

void update_printer_asset_plugins(DynamicPrintConfig &config, const ConfigOptionStrings *fallback_manifest)
{
    auto *names_option = config.option<ConfigOptionStrings>("printer_asset_plugins");
    if (names_option == nullptr)
        return;

    auto *manifest = config.option<ConfigOptionStrings>("printer_plugins", true);
    if (manifest == nullptr)
        return;

    const std::vector<const ConfigOptionStrings *> manifests{manifest, fallback_manifest};
    std::vector<std::string>                       names;
    std::vector<std::string>                       exact_refs;
    for (const char *key : {"bed_custom_texture", "bed_custom_model"}) {
        const auto                          *value = config.option<ConfigOptionString>(key);
        const std::optional<PrinterAssetRef> ref   = value != nullptr ? parse_printer_asset_ref(value->value) : std::nullopt;
        if (!ref)
            continue;
        std::string name = PluginPrinterAssets::instance().capability_name(*ref);
        if (name.empty())
            name = installed_capability_name(*ref);
        if (name.empty())
            name = manifest_capability_name(manifests, *ref, names_option->values);
        if (!name.empty() && std::find(names.begin(), names.end(), name) == names.end())
            names.push_back(name);

        // Seed the exact entry that names this bed file's pack before the manifest is rebuilt. The
        // rebuild resolves a capability by name alone, so without the entry it would swap in another
        // pack (or a printer agent) of the same name. An installed pack is seeded from its own
        // descriptor, since a pack picked now may not be in the manifest yet; a pack that is not
        // installed here keeps the exact entry the current or saved manifest holds for it.
        std::string seed = installed_pack_ref(*ref);
        if (seed.empty()) {
            std::vector<std::string> known_names = names_option->values;
            for (const std::string &named : names)
                if (std::find(known_names.begin(), known_names.end(), named) == known_names.end())
                    known_names.push_back(named);
            seed_exact_manifest_refs(manifests, *ref, known_names, exact_refs);
        } else if (std::find(exact_refs.begin(), exact_refs.end(), seed) == exact_refs.end()) {
            exact_refs.push_back(std::move(seed));
        }
    }

    for (const std::string &entry : exact_refs)
        if (std::find(manifest->values.begin(), manifest->values.end(), entry) == manifest->values.end())
            manifest->values.push_back(entry);

    names_option->values = std::move(names);
    config.update_plugin_manifest();

    std::vector<std::string> unique;
    for (std::string &value : manifest->values)
        if (std::find(unique.begin(), unique.end(), value) == unique.end())
            unique.push_back(std::move(value));
    manifest->values = std::move(unique);
}

} // namespace Slic3r
