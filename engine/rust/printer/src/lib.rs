//! Printer communication module for BambuDrape
//! 
//! Provides Rust implementations of printer communication adapters
//! for 3D printers.

#![allow(unused)]

/// Printer connection types
#[derive(Clone, Debug, PartialEq)]
pub enum ConnectionType {
    Serial,
    Http,
    Https,
    Ssh,
    WebSocket,
}

/// Printer brand types
#[derive(Clone, Debug, PartialEq)]
pub enum PrinterBrand {
    Bambu,
    Duet,
    Elegoo,
    Marlin,
    RepRap,
    Custom,
}

/// Printer configuration
#[derive(Clone, Debug)]
pub struct PrinterConfig {
    pub brand: PrinterBrand,
    pub connection: ConnectionType,
    pub host: String,
    pub port: u16,
    pub tls_config: Option<TlsConfig>,
    pub secret: Option<String>,
    pub serial_port: Option<String>,
    pub baud_rate: Option<u32>,
}

/// TLS configuration
#[derive(Clone, Debug)]
pub struct TlsConfig {
    pub ca_cert: Option<String>,
    pub client_cert: Option<String>,
    pub client_key: Option<String>,
    pub insecure: bool,
}

/// Printer status
#[derive(Clone, Debug, Default)]
pub struct PrinterStatus {
    pub online: bool,
    pub state: String,
    pub layer: Option<usize>,
    pub progress: Option<f64>,
    pub elapsed: Option<i32>,
    pub estimate: Option<i32>,
    pub remaining: Option<i32>,
    pub nozzle_temps: Vec<PrinterTemp>,
    pub bed_temp: Option<PrinterTemp>,
    pub chamber_temp: Option<PrinterTemp>,
    pub fans: Option<std::collections::HashMap<String, f64>>,
    pub nozzle: Option<usize>,
    pub file: Option<String>,
    pub messages: Vec<PrinterMessage>,
}

/// Nozzle temperature
#[derive(Clone, Debug, Default)]
pub struct PrinterTemp {
    pub actual: f64,
    pub target: f64,
}

/// Printer message
#[derive(Clone, Debug, Default)]
pub struct PrinterMessage {
    pub code: String,
    pub message: String,
}

/// Command state
#[derive(Clone, Debug, PartialEq)]
pub enum CommandState {
    Pending,
    Confirmed,
    Rejected,
    Unconfirmed,
}

/// Command result
#[derive(Clone, Debug)]
pub struct CommandResult {
    pub state: CommandState,
    pub error: Option<String>,
    pub code: Option<String>,
    pub step: Option<String>,
    pub trays: Vec<std::collections::HashMap<String, serde_json::Value>>,
}

#[cfg(test)]
mod tests {
    use super::*;
    
    #[test]
    fn test_defaults() {
        let config = PrinterConfig {
            brand: PrinterBrand::Bambu,
            connection: ConnectionType::Http,
            host: "192.168.1.100".to_string(),
            port: 80,
            tls_config: None,
            secret: None,
            serial_port: None,
            baud_rate: None,
        };
        assert_eq!(config.brand, PrinterBrand::Bambu);
        assert_eq!(config.port, 80);
    }
    
    #[test]
    fn test_status_default() {
        let status = PrinterStatus::default();
        assert!(!status.online);
        assert!(status.state.is_empty());
    }
}

